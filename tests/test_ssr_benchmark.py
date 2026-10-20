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
import io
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
        "tools": {"str_genotyper": "hipstr", "small_variant_callers": ["pop_var_caller", "gatk"]},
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
        "callers": ["pop_var_caller", "gatk"],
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
    assert config.tools == ("hipstr", "pop_var_caller", "gatk")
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
        "pop_var_caller": root / "pop_var_caller" / SAMPLE,
        "gatk": root / "gatk" / SAMPLE,
    }
    assert {run.tool: run.happy_prefix for run in full if run.tool != "hipstr"} == {
        "pop_var_caller": root / "benchmark" / SAMPLE / "pop_var_caller",
        "gatk": root / "benchmark" / SAMPLE / "gatk",
    }


def test_the_example_config_loads() -> None:
    from snp_pipeline.project_config import RegionSource

    example = Path(__file__).resolve().parents[1] / "config" / "ssr_benchmark.example.yaml"
    config = load_ssr_benchmark_config(example)
    assert config.tools[0] == "hipstr"
    assert len(config.cells) == 1 + 6 * 3
    assert config.schema_version == "ssr-benchmark-config-v3"
    assert config.loci_regions == RegionSource(sample_field="confident_bed")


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
        for caller in ("pop_var_caller", "gatk"):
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
    kwargs.setdefault("study_root", study.root)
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
    assert manifest["rules"]["length_genotype"]["version"] == "ssr-length-genotype-v2"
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
        study.run_dir("pop_var_caller", 300.0) / "run_metadata.json",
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


# -- v2 configs build what they built before ------------------------------------------------

# Each table of the v2 fixture study, as the build wrote it before v3 existed, with
# the temporary directory spelled <tmp> and the checksums of the fixture's gzip
# files -- whose header carries the second they were written -- masked. A v2
# config's single regions field still means both the loci regions and the
# calling regions, and its strata still sum to hap.py's whole summary, so not
# one other byte may move.
V2_GOLDEN_TABLE_SHA256 = {
    "ssr_loci.tsv": "a4ae3ba628410709b884671a41adeaae9efe106b5031ec8baeed941fc4358b19",
    "ssr_typed_region_summary.tsv": (
        "fe3871b71e37c9fc55b3749e666866a497eb9bc9e46f63d1c2b38b10bdc4673e"
    ),
    "ssr_input_runs.tsv": "da3babacdd2131d551d19ea65d0bc175745a65253c6334aecce6525fdcf54ed0",
    "ssr_truth_genotypes.tsv": "585c4b85cfae899633ba8a245f671f34c14caf8ac206064825a072385670199d",
    "ssr_locus_genotypes.tsv": "68b886736ca7c62942cce6a2fc8c2fd684648dbca1c0652e726638a191c0d48a",
    "ssr_truth_concordance_summary.tsv": (
        "877a2ecb08e8c0a45189d82a95b02fb8a8b5073ad12168fbe0a74db9c29175fe"
    ),
    "ssr_coverage_consistency_summary.tsv": (
        "e562711bfae051cfe5eadbda4031ca236638a276dc9fa73350c7dfacdc53ca31"
    ),
    "ssr_tool_concordance_summary.tsv": (
        "b851774c54ed6dabb6aaaf884628fa648576f0a30fbbee807f7ff1e7bdd61edc"
    ),
    "ssr_small_variant_accuracy_by_stratum.tsv": (
        "a92d09c07534b0f04636f71856d6543fab66da5e5c552b8184cff084005ced77"
    ),
}
# Columns holding the sha256 of a gzip file the fixture wrote: not the build's.
FIXTURE_TIME_DEPENDENT_COLUMNS = ("genotype_vcf_sha256", "happy_vcf_sha256")


def table_bytes(
    study: Study, tmp_path: Path, *, also_masked: dict[str, str] | None = None
) -> dict[str, bytes]:
    """Every table as written, with the temporary directory spelled <tmp> and
    the checksums of the fixture's gzip files masked; ``also_masked`` masks a
    further column of one table (filename -> column)."""
    tables = {}
    for spec in SSR_TABLES.values():
        text = (study.tables / spec.filename).read_text(encoding="utf-8")
        rows = list(csv.reader(io.StringIO(text.replace(str(tmp_path), "<tmp>")), delimiter="\t"))
        hidden = set(FIXTURE_TIME_DEPENDENT_COLUMNS)
        if also_masked and spec.filename in also_masked:
            hidden.add(also_masked[spec.filename])
        masked = [i for i, name in enumerate(rows[0]) if name in hidden]
        out = io.StringIO()
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for number, row in enumerate(rows):
            writer.writerow(
                "<sha256>" if number and index in masked and value else value
                for index, value in enumerate(row)
            )
        tables[spec.filename] = out.getvalue().encode("utf-8")
    return tables


def test_a_v2_config_builds_the_tables_it_built_before(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    assert load_ssr_benchmark_config(study.config_path).schema_version == "ssr-benchmark-config-v2"

    build(study)

    assert {
        name: hashlib.sha256(content).hexdigest()
        for name, content in table_bytes(study, tmp_path).items()
    } == V2_GOLDEN_TABLE_SHA256


# -- v3: the loci regions apart from the calling regions --------------------------------------

V3 = "ssr-benchmark-config-v3"
LOCI_FIELD = "confident_bed"  # the fixture machine's field naming HG002.bed
STRATA_FILE = SSR_TABLES["small_variant_strata"].filename
# Bases of the fixture contig outside the loci regions (chr1:1000-1200) and inside
# the truth's confident regions (chr1:900-1250): what a whole-genome call and a
# hap.py run over the confident BED see, and the SSR strata must not.


def snp_at(position: int) -> str:
    """A heterozygous SNP at a 1-based position of the fixture contig."""
    ref = SEQUENCE[position - 1]
    return f"chr1\t{position}\t.\t{ref}\t{'A' if ref != 'A' else 'C'}\t50\tPASS\t.\tGT\t0/1"


OUTSIDE_FP = snp_at(951)
OUTSIDE_FN = snp_at(1231)


def v3_config_mapping(**overrides) -> dict:
    mapping = config_mapping(schema_version=V3, loci_regions={"sample_field": LOCI_FIELD})
    del mapping["regions_field"]
    mapping.update(overrides)
    return mapping


def write_v3_loci_manifest(study: Study, sample: str = SAMPLE) -> None:
    """Loci the retired experimental binary typed: a hipstr-loci-v3 manifest,
    no catalog, and the window it ran with."""
    path = study.root / "data" / "hipstr_loci" / sample / f"{sample}.loci_manifest.json"

    def to_v3(payload: dict) -> None:
        payload["schema_version"] = "hipstr-loci-v3"
        provenance = payload["provenance"]
        provenance.pop("repeat_catalog", None)
        provenance["pop_var_caller"].update(
            binary_container_path="/opt/pop_var_caller/target/release/exp_binary",
            version="exp_binary 0.1.0",
        )
        payload["loci_regions"] = {"sample_field": LOCI_FIELD}
        payload["type_regions"] = {
            "tool": "exp_binary type-regions",
            "header": {"tool": "exp_binary type-regions"},
            "window_bp": {"value": 100000},
        }

    edit_json(path, to_v3)


V4_CATALOG = {
    "path": "data/catalogs/ref.fa.repeats.parquet",
    "size_bytes": 1234,
    "sha256": "e" * 64,
    "sha256_pinned": "e" * 64,
    "build_record": None,
    "reference_view": {
        "path": "data/catalogs/ref.fa",
        "is_the_fasta": False,
        "fai": "data/catalogs/ref.fa.fai",
    },
}


def write_v4_loci_manifest(study: Study, sample: str = SAMPLE) -> None:
    """The loci as the build writes them now: a hipstr-loci-v4 manifest, typed
    by pvc type-regions from the repeat catalog it records."""
    path = study.root / "data" / "hipstr_loci" / sample / f"{sample}.loci_manifest.json"

    def to_v4(payload: dict) -> None:
        payload["schema_version"] = "hipstr-loci-v4"
        provenance = payload["provenance"]
        provenance["repeat_catalog"] = V4_CATALOG
        provenance["pop_var_caller"].update(
            binary_container_path="/opt/pop_var_caller/target/release/pvc",
            version="pvc 0.1.0",
        )
        payload["loci_regions"] = {"sample_field": LOCI_FIELD}
        payload["type_regions"] = {
            "tool": "pvc type-regions",
            "header": {"tool": "pvc type-regions"},
        }

    edit_json(path, to_v4)


def record_calling_bed(run_metadata: Path, bed: Path, recorded_path: str | None = None) -> None:
    """What run_caller records of the BED a run called over: path, size, mtime."""
    stat = bed.stat()
    edit_json(
        run_metadata,
        lambda payload: payload["inputs"].update(
            intervals_bed={
                "path": recorded_path or str(bed),
                "size_bytes": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
            }
        ),
    )


def caller_runs(study: Study, sample: str = SAMPLE):
    """(run directory, hap.py prefix) of every small-variant caller run of a sample."""
    for coverage in (300.0, 5.0):
        for caller in ("pop_var_caller", "gatk"):
            run_dir = study.run_dir(caller, coverage)
            prefix = study.happy_prefix(caller, coverage)
            if sample != SAMPLE:
                run_dir = Path(str(run_dir).replace(SAMPLE, sample).replace(
                    SAMPLE.lower(), sample.lower()))
                prefix = Path(str(prefix).replace(SAMPLE, sample).replace(
                    SAMPLE.lower(), sample.lower()))
            yield coverage, caller, run_dir, prefix


def write_v3_study(
    tmp_path: Path,
    *,
    calling_bed: str = "chr1\t0\t1300\n",
    happy_bed: Path | None = None,
    outside_records: bool = True,
    **config_overrides,
) -> Study:
    """The fixture study as decision 6 runs it: callers over the whole contig,
    hap.py over the truth's confident regions, the loci over HG002.bed inside both.

    With ``outside_records`` every hap.py run also decides a false positive and a
    false negative outside the loci regions: its summary counts them, its
    restriction to the loci regions does not.
    """
    study = write_study(tmp_path)
    source = study.root / "source"
    calling = source / "calling.bed"
    calling.write_text(calling_bed, encoding="utf-8")
    happy_regions = happy_bed or source / "HG002.confident.bed"
    write_config(study.config_path, v3_config_mapping(**config_overrides))
    write_v4_loci_manifest(study)
    truth = [*TRUTH, OUTSIDE_FN] if outside_records else TRUTH
    for coverage, _caller, run_dir, prefix in caller_runs(study):
        record_calling_bed(run_dir / "run_metadata.json", calling)
        edit_json(
            Path(f"{prefix}.runinfo.json"),
            lambda payload: payload["final_args"].update(fp_bedfile=str(happy_regions)),
        )
        query = CALLER_RECORDS[(coverage, 42)]
        if outside_records:
            query = [*query, OUTSIDE_FP]
        write_gz(Path(f"{prefix}.vcf.gz"), happy_text(truth, query))
        Path(f"{prefix}.summary.csv").write_text(happy_summary(truth, query), encoding="utf-8")
    return study


def read_manifest(study: Study) -> dict:
    return json.loads((study.tables / "ssr_build_manifest.json").read_text())


def read_sidecar(study: Study, filename: str) -> dict:
    return json.loads(Path(f"{study.tables / filename}.metadata.json").read_text())


# -- the config


def test_a_v3_config_names_its_loci_regions_and_restates_no_calling_regions(
    tmp_path: Path,
) -> None:
    from snp_pipeline.project_config import RegionSource

    config = load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", v3_config_mapping()))

    assert config.schema_version == V3
    assert config.loci_regions == RegionSource(sample_field=LOCI_FIELD)
    assert config.loci_inside_run_regions is True

    interval = load_ssr_benchmark_config(
        write_config(tmp_path / "c.yaml", v3_config_mapping(loci_regions={"interval": "ssr"}))
    )
    assert interval.loci_regions == RegionSource(interval="ssr")


def test_a_v2_config_reads_its_regions_field_as_both_regions(tmp_path: Path) -> None:
    from snp_pipeline.project_config import RegionSource

    config = load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", config_mapping()))

    assert config.loci_regions == RegionSource(sample_field="confident_bed")
    assert config.loci_inside_run_regions is False


@pytest.mark.parametrize(
    ("change", "named"),
    [
        (lambda m: m.update(regions_field="confident_bed"), "regions_field"),
        (lambda m: m.pop("loci_regions"), "loci_regions"),
        (lambda m: m.update(loci_regions={"sample_field": "a", "interval": "b"}), "loci_regions"),
        (lambda m: m.update(loci_regions="confident_bed"), "loci_regions"),
        (lambda m: m.update(calling_regions="grch38_chr1_22"), "calling_regions"),
    ],
)
def test_a_v3_config_refuses_a_restated_or_ambiguous_region(
    tmp_path: Path, change, named: str
) -> None:
    mapping = v3_config_mapping()
    change(mapping)

    with pytest.raises(InputValidationError) as error:
        load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", mapping))

    assert error.value.code == "SSR_CONFIG_INVALID"
    assert named in str(error.value)


# -- a v3 build, and what it records


def test_loci_inside_the_calling_and_the_confident_regions_build(tmp_path: Path) -> None:
    study = write_v3_study(tmp_path)

    build(study)

    manifest = read_manifest(study)
    assert manifest["schema_version"] == "ssr-build-manifest-v2"
    assert manifest["loci_regions"] == {"sample_field": LOCI_FIELD}
    assert manifest["study_root"] == str(study.root)
    assert manifest["checks"]["loci_inside_calling_regions"]
    assert manifest["checks"]["loci_inside_happy_regions"]
    assert manifest["checks"]["happy_vcf_sums_to_happy_summary"]
    # Two counts of one filtered list cannot disagree: no such check is claimed.
    assert "strata_sum_to_happy_summary" not in manifest["checks"]
    assert "strata_sum_to_restricted_happy_vcf" not in manifest["checks"]
    calling = manifest["calling_regions"]
    assert calling["read_from"].startswith("each caller run's run_metadata.json")
    assert calling["coverage_benchmark_calling_regions"] is None
    calling_bed = study.root / "source" / "calling.bed"
    runs = calling["runs"][SAMPLE]
    assert len(runs) == 4
    assert {entry["intervals_bed_sha256"] for entry in runs} == {sha256(calling_bed)}
    assert all("fp_bedfile" not in entry for entry in runs)
    confident = study.root / "source" / "HG002.confident.bed"
    happy = manifest["happy_regions"]["runs"][SAMPLE]
    assert {entry["fp_bedfile_sha256"] for entry in happy} == {sha256(confident)}
    assert all("intervals_bed" not in entry for entry in happy)
    assert manifest["inputs"][str(calling_bed)]["role"] == "caller.intervals_bed"
    loci = manifest["loci"][SAMPLE]
    assert loci["loci_manifest"]["schema_version"] == "hipstr-loci-v4"
    assert loci["type_regions_tool"] == "pvc type-regions"
    assert loci["pop_var_caller_binary"] == "/opt/pop_var_caller/target/release/pvc"
    assert loci["pop_var_caller_version"] == "pvc 0.1.0"
    assert loci["pop_var_caller_binary_sha256"] == "b" * 64
    assert loci["repeat_catalog"] == {
        "path": V4_CATALOG["path"],
        "sha256": V4_CATALOG["sha256"],
        "size_bytes": V4_CATALOG["size_bytes"],
        "reference_view": V4_CATALOG["reference_view"]["path"],
    }
    assert "type_regions_window_bp" not in loci


def test_a_v3_build_versions_its_strata_table_and_says_what_it_counted(tmp_path: Path) -> None:
    study = write_v3_study(tmp_path)

    build(study)

    strata = read_sidecar(study, STRATA_FILE)
    assert strata["schema_version"] == "ssr-small-variant-accuracy-by-stratum-v3"
    assert "inside the loci regions" in strata["description"]
    assert strata["loci_regions"] == {"sample_field": LOCI_FIELD}
    assert "REF" in strata["happy_records_counted"]
    assert {row["schema_version"] for row in read_table(study, "small_variant_strata")} == {
        "ssr-small-variant-accuracy-by-stratum-v3"
    }
    for spec in SSR_TABLES.values():
        if spec.key == "small_variant_strata":
            continue
        sidecar = read_sidecar(study, spec.filename)
        assert sidecar["schema_version"] == spec.schema_version
        assert "loci_regions" not in sidecar


def test_a_v2_build_keeps_its_versions_and_its_sidecars_gain_no_v3_keys(tmp_path: Path) -> None:
    study = write_study(tmp_path)

    build(study)

    assert read_manifest(study)["schema_version"] == "ssr-build-manifest-v1"
    for spec in SSR_TABLES.values():
        sidecar = read_sidecar(study, spec.filename)
        assert sidecar["schema_version"] == spec.schema_version
        assert not {"loci_regions", "happy_records_counted", "strata_reconciled_against"} & set(
            sidecar
        )
    assert read_sidecar(study, STRATA_FILE)["schema_version"] == (
        "ssr-small-variant-accuracy-by-stratum-v2"
    )


def test_strata_count_only_hap_py_records_inside_the_loci_regions(tmp_path: Path) -> None:
    """hap.py over the confident BED decides variants outside the loci regions;
    its summary counts them, and the strata, which describe the loci regions,
    must not."""
    study = write_v3_study(tmp_path)
    summary = parse_happy_summary(
        Path(f"{study.happy_prefix('gatk', 300.0)}.summary.csv").read_text(), source="s"
    )
    assert (summary["SNP"].truth_fn, summary["SNP"].query_fp) == (1, 1)

    build(study)

    strata = read_table(study, "small_variant_strata")
    (snp_all,) = rows_where(
        strata, sample_id=SAMPLE, caller="gatk", coverage="300.0", variant_type="SNP",
        stratum="ALL",
    )
    assert (snp_all["truth_tp"], snp_all["truth_fn"], snp_all["query_fp"]) == ("1", "0", "0")
    (outside,) = rows_where(
        strata, sample_id=SAMPLE, caller="gatk", coverage="300.0", variant_type="SNP",
        stratum="outside_typed_regions",
    )
    assert (outside["truth_fn"], outside["query_fp"]) == ("0", "0")


def test_a_v2_build_still_counts_every_hap_py_record_against_the_whole_summary(
    tmp_path: Path,
) -> None:
    """v2: the regions are one BED, so a record outside it -- a query UNK or FP
    hap.py still writes -- is counted, and the strata sum to the summary."""
    study = write_study(tmp_path)
    for coverage, _caller, _run_dir, prefix in caller_runs(study):
        query = [*CALLER_RECORDS[(coverage, 42)], OUTSIDE_FP]
        write_gz(Path(f"{prefix}.vcf.gz"), happy_text(TRUTH, query))
        Path(f"{prefix}.summary.csv").write_text(happy_summary(TRUTH, query), encoding="utf-8")

    build(study)

    strata = read_table(study, "small_variant_strata")
    (snp_all,) = rows_where(
        strata, sample_id=SAMPLE, caller="gatk", coverage="300.0", variant_type="SNP",
        stratum="ALL",
    )
    assert snp_all["query_fp"] == "1"


def test_a_hap_py_vcf_that_disagrees_with_its_own_summary_is_still_refused(
    tmp_path: Path,
) -> None:
    """The restriction does not drop the check that the per-variant VCF was read
    as hap.py counted it: all of its records still sum to its summary."""
    study = write_v3_study(tmp_path)
    prefix = study.happy_prefix("gatk", 5.0)
    Path(f"{prefix}.summary.csv").write_text(happy_summary(TRUTH, [SNP]), encoding="utf-8")

    with pytest.raises(ComparisonError) as error:
        build(study)

    assert error.value.code == "SSR_HAPPY_VCF_DISAGREES_WITH_SUMMARY"
    assert not study.tables.exists()


def test_a_v3_config_whose_regions_are_all_one_bed_builds_the_v2_tables(tmp_path: Path) -> None:
    """Equality is a special case of containment: over the v2 fixture, where the
    callers, hap.py and the loci share one BED and hap.py decided nothing
    outside it, the v3 build writes the v2 tables byte for byte, but for the
    strata table's version."""
    v2 = write_study(tmp_path / "v2")
    build(v2)
    v3 = write_study(tmp_path / "v3")
    write_config(v3.config_path, v3_config_mapping())
    for _coverage, _caller, run_dir, _prefix in caller_runs(v3):
        record_calling_bed(run_dir / "run_metadata.json", v3.root / "source" / "HG002.bed")
    build(v3)

    masked = {STRATA_FILE: "schema_version"}
    assert table_bytes(v3, tmp_path / "v3", also_masked=masked) == table_bytes(
        v2, tmp_path / "v2", also_masked=masked
    )


# -- the checks v3 keeps from v2, on both fixtures


def _other_query_vcf(study: Study) -> None:
    edit_json(
        Path(f"{study.happy_prefix('gatk', 5.0)}.runinfo.json"),
        lambda payload: payload["final_args"].update(vcf2="somewhere/else.vcf.gz"),
    )


def _normalization_not_split(study: Study) -> None:
    edit_json(
        study.run_dir("gatk", 300.0) / "run_metadata.json",
        lambda payload: payload["normalization"].update(split_multiallelic=False),
    )


def _happy_older_than_its_vcf(study: Study) -> None:
    normalized = study.run_dir("gatk", 5.0) / "normalized.vcf.gz"
    summary = Path(f"{study.happy_prefix('gatk', 5.0)}.summary.csv")
    stamp = normalized.stat().st_mtime_ns
    os.utime(summary, ns=(stamp - 10**9, stamp - 10**9))


@pytest.mark.parametrize("fixture", ["v2", "v3"])
@pytest.mark.parametrize(
    ("spoil", "code"),
    [
        (_other_query_vcf, "SSR_HAPPY_INPUTS_MISMATCH"),
        (_normalization_not_split, "SSR_CALLER_NORMALIZATION_UNEXPECTED"),
        (_happy_older_than_its_vcf, "SSR_HAPPY_STALE"),
    ],
)
def test_the_run_checks_v3_keeps_from_v2_refuse_on_both(
    tmp_path: Path, fixture: str, spoil, code: str
) -> None:
    study = write_study(tmp_path) if fixture == "v2" else write_v3_study(tmp_path)
    spoil(study)

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == code
    assert not study.tables.exists()


# -- containment, run by run


def test_loci_outside_a_runs_calling_regions_are_refused_with_the_bases_uncovered(
    tmp_path: Path,
) -> None:
    study = write_v3_study(tmp_path, calling_bed="chr1\t0\t1150\n")

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_LOCI_OUTSIDE_CALLING_REGIONS"
    assert error.value.context["uncovered_bases"] == 50
    assert "50" in str(error.value) and "chr1:1150-1200" in str(error.value)
    assert not study.tables.exists()


def test_every_uncovered_interval_is_counted_and_named(tmp_path: Path) -> None:
    study = write_v3_study(tmp_path, calling_bed="chr1\t0\t1010\nchr1\t1020\t1190\n")
    # Overlapping and unsorted loci regions are one region first.
    (study.root / "source" / "HG002.bed").write_text(
        "chr1\t1100\t1200\nchr1\t1000\t1150\n", encoding="utf-8"
    )
    write_loci_manifest(study.loci_dir, study.root / "source" / "HG002.bed")
    write_v4_loci_manifest(study)

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_LOCI_OUTSIDE_CALLING_REGIONS"
    assert error.value.context["uncovered_bases"] == 20
    assert error.value.context["uncovered"] == ["chr1:1010-1020", "chr1:1190-1200"]
    assert "chr1:1010-1020, chr1:1190-1200" in str(error.value)


def test_one_runs_narrower_calling_regions_are_refused(tmp_path: Path) -> None:
    """Every run is checked, not only a sample's first."""
    study = write_v3_study(tmp_path)
    narrow = study.root / "source" / "narrow.bed"
    narrow.write_text("chr1\t0\t1150\n", encoding="utf-8")
    record_calling_bed(study.run_dir("gatk", 5.0) / "run_metadata.json", narrow)

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_LOCI_OUTSIDE_CALLING_REGIONS"
    assert error.value.context["run"] == "gatk HG002 5x seed 42"


def test_one_hap_py_runs_narrower_regions_are_refused(tmp_path: Path) -> None:
    study = write_v3_study(tmp_path)
    narrow = study.root / "source" / "narrow.bed"
    narrow.write_text("chr1\t990\t1100\n", encoding="utf-8")
    edit_json(
        Path(f"{study.happy_prefix('pop_var_caller', 5.0)}.runinfo.json"),
        lambda payload: payload["final_args"].update(fp_bedfile=str(narrow)),
    )

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_LOCI_OUTSIDE_HAPPY_REGIONS"
    assert error.value.context["uncovered_bases"] == 100
    assert error.value.context["run"] == "pop_var_caller HG002 5x seed 42"
    assert not study.tables.exists()


def test_a_v3_hap_py_run_with_no_confident_regions_is_refused(tmp_path: Path) -> None:
    study = write_v3_study(tmp_path)
    edit_json(
        Path(f"{study.happy_prefix('gatk', 5.0)}.runinfo.json"),
        lambda payload: payload["final_args"].pop("fp_bedfile"),
    )

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_HAPPY_INPUTS_MISMATCH"


def test_loci_outside_the_truth_confident_regions_are_refused_with_the_bases_uncovered(
    tmp_path: Path,
) -> None:
    study = write_v3_study(tmp_path)
    (study.root / "source" / "HG002.confident.bed").write_text(
        "chr1\t900\t1100\n", encoding="utf-8"
    )

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_BED_OUTSIDE_TRUTH_CONFIDENT"
    assert error.value.context["uncovered_bases"] == 100
    assert "100" in str(error.value)


def test_a_gzipped_truth_confident_bed_is_read_as_its_intervals(tmp_path: Path) -> None:
    study = write_v3_study(tmp_path)
    confident = study.root / "source" / "HG002.confident.bed.gz"
    write_gz(confident, "chr1\t900\t1100\n")
    machine = yaml.safe_load(study.machine_path.read_text())
    machine["datasets"]["giab_trio"]["samples"][SAMPLE]["truth_confident_bed"] = str(confident)
    study.machine_path.write_text(yaml.safe_dump(machine), encoding="utf-8")

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_BED_OUTSIDE_TRUTH_CONFIDENT"
    assert error.value.context["uncovered_bases"] == 100


# -- each run's calling BED: found where the run recorded it, as it was


def test_a_caller_run_that_recorded_no_calling_regions_is_refused(tmp_path: Path) -> None:
    study = write_v3_study(tmp_path)
    edit_json(
        study.run_dir("gatk", 5.0) / "run_metadata.json",
        lambda payload: payload["inputs"].pop("intervals_bed"),
    )

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_CALLER_REGIONS_UNRECORDED"


def relativize(study: Study, recorded_prefix: str) -> None:
    """Record every run's calling BED and hap.py BED the way run_caller does: by
    the path relative to the study root (or, inside the container, /workspace)."""
    calling = study.root / "source" / "calling.bed"
    for _coverage, _caller, run_dir, prefix in caller_runs(study):
        record_calling_bed(
            run_dir / "run_metadata.json", calling, f"{recorded_prefix}source/calling.bed"
        )
        edit_json(
            Path(f"{prefix}.runinfo.json"),
            lambda payload: payload["final_args"].update(
                fp_bedfile=f"{recorded_prefix}source/HG002.confident.bed"
            ),
        )


@pytest.mark.parametrize("recorded_prefix", ["", "/workspace/"])
def test_recorded_paths_resolve_against_the_study_root_from_any_directory(
    tmp_path: Path, monkeypatch, recorded_prefix: str
) -> None:
    study = write_v3_study(tmp_path)
    relativize(study, recorded_prefix)
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    build(study)

    runs = read_manifest(study)["calling_regions"]["runs"][SAMPLE]
    assert {entry["intervals_bed"] for entry in runs} == {
        str(study.root / "source" / "calling.bed")
    }


def test_a_recorded_calling_bed_that_is_not_there_is_refused(tmp_path: Path) -> None:
    study = write_v3_study(tmp_path)
    relativize(study, "")

    with pytest.raises(InputValidationError) as error:
        build(study, study_root=tmp_path / "not_the_study")

    assert error.value.code == "SSR_RUN_REGIONS_MISSING"


def test_a_calling_bed_changed_since_its_run_is_refused(tmp_path: Path) -> None:
    """Containment reads the BED as it is now; it must be the one the run used."""
    study = write_v3_study(tmp_path)
    calling = study.root / "source" / "calling.bed"
    calling.write_text("chr1\t0\t1301\n", encoding="utf-8")

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_RUN_REGIONS_CHANGED"
    assert not study.tables.exists()


def test_a_calling_bed_whose_recorded_checksum_differs_is_refused(tmp_path: Path) -> None:
    study = write_v3_study(tmp_path)
    edit_json(
        study.run_dir("gatk", 5.0) / "run_metadata.json",
        lambda payload: payload["inputs"]["intervals_bed"].update(
            checksum={"algorithm": "md5", "value": "0" * 32}
        ),
    )

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "SSR_RUN_REGIONS_CHANGED"


# -- where the loci regions come from


def test_loci_regions_may_be_one_interval_of_the_machine(tmp_path: Path) -> None:
    """The interval is used even where the sample field names another file --
    here one that does not exist."""
    study = write_v3_study(tmp_path, loci_regions={"interval": "ssr_loci"})
    other = study.root / "source" / "ssr_loci.bed"
    other.write_text("chr1\t1000\t1200\n", encoding="utf-8")
    machine = yaml.safe_load(study.machine_path.read_text())
    machine["intervals"] = {"ssr_loci": str(other)}
    machine["datasets"]["giab_trio"]["samples"][SAMPLE]["confident_bed"] = str(
        study.root / "source" / "missing.bed"
    )
    study.machine_path.write_text(yaml.safe_dump(machine), encoding="utf-8")
    edit_json(
        study.loci_dir / f"{SAMPLE}.loci_manifest.json",
        lambda payload: payload["provenance"]["regions_bed"].update(path=str(other)),
    )

    build(study)

    assert read_manifest(study)["loci_regions"] == {"interval": "ssr_loci"}
    assert read_manifest(study)["loci"][SAMPLE]["regions_bed"]["path"] == str(other)


def test_a_sample_field_that_names_nothing_is_refused_with_the_machines_code(
    tmp_path: Path,
) -> None:
    study = write_v3_study(tmp_path, loci_regions={"sample_field": "ssr_bed"})

    with pytest.raises(InputValidationError) as error:
        build(study)

    assert error.value.code == "MACHINE_CONFIG_SAMPLE_FIELD_MISSING"


def add_sample(study: Study, sample: str, *, loci_bed: str) -> None:
    """A second sample: HG002's files under its own name, with its own loci regions."""

    def renamed(text: str) -> str:
        return text.replace(SAMPLE, sample).replace(SAMPLE.lower(), sample.lower())

    def gunzip(path: Path) -> str:
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            return handle.read()

    source = study.root / "source"
    bed = source / f"{sample}.bed"
    bed.write_text(loci_bed, encoding="utf-8")
    (source / f"{sample}.confident.bed").write_text(
        (source / "HG002.confident.bed").read_text(), encoding="utf-8"
    )
    write_gz(source / f"{sample}.truth.vcf.gz", renamed(gunzip(source / "HG002.truth.vcf.gz")))
    machine = yaml.safe_load(study.machine_path.read_text())
    samples = machine["datasets"]["giab_trio"]["samples"]
    samples[sample] = {key: renamed(value) for key, value in samples[SAMPLE].items()}
    study.machine_path.write_text(yaml.safe_dump(machine), encoding="utf-8")

    loci_dir = study.loci_dir.parent / sample
    loci_dir.mkdir()
    for suffix in ("typed_regions.tsv", "hipstr_regions.tsv"):
        (loci_dir / f"{sample}.{suffix}").write_text(
            (study.loci_dir / f"{SAMPLE}.{suffix}").read_text(), encoding="utf-8"
        )
    manifest = json.loads(renamed((study.loci_dir / f"{SAMPLE}.loci_manifest.json").read_text()))
    manifest["provenance"]["regions_bed"] = {"path": str(bed), "sha256": sha256(bed)}
    write_json(loci_dir / f"{sample}.loci_manifest.json", manifest)

    for coverage in (300.0, 5.0):
        hipstr_run = Path(renamed(str(study.run_dir("hipstr", coverage))))
        original = study.run_dir("hipstr", coverage)
        write_gz(hipstr_run / "raw.vcf.gz", renamed(gunzip(original / "raw.vcf.gz")))
        for name in ("exit_status.json", "run_metadata.json"):
            write_json(hipstr_run / name, json.loads(renamed((original / name).read_text())))
    for _coverage, caller, run_dir, prefix in caller_runs(study, sample):
        original = Path(str(run_dir).replace(sample, SAMPLE).replace(sample.lower(), "hg002"))
        original_prefix = Path(
            str(prefix).replace(sample, SAMPLE).replace(sample.lower(), "hg002")
        )
        normalized = write_gz(
            run_dir / "normalized.vcf.gz", renamed(gunzip(original / "normalized.vcf.gz"))
        )
        write_gz(run_dir / "raw.vcf.gz", renamed(gunzip(original / "raw.vcf.gz")))
        write_json(run_dir / "exit_status.json", {"success": True, "exit_code": 0})
        metadata = json.loads(renamed((original / "run_metadata.json").read_text()))
        metadata["outputs"]["normalized.vcf.gz"]["size_bytes"] = normalized.stat().st_size
        metadata["inputs"]["intervals_bed"] = json.loads(
            (original / "run_metadata.json").read_text()
        )["inputs"]["intervals_bed"]
        write_json(run_dir / "run_metadata.json", metadata)
        write_gz(Path(f"{prefix}.vcf.gz"), gunzip(Path(f"{original_prefix}.vcf.gz")))
        Path(f"{prefix}.summary.csv").write_text(
            Path(f"{original_prefix}.summary.csv").read_text(), encoding="utf-8"
        )
        write_json(
            Path(f"{prefix}.runinfo.json"),
            json.loads(renamed(Path(f"{original_prefix}.runinfo.json").read_text())),
        )
    layout = yaml.safe_load((study.config_path.parent / "coverage_benchmark.yaml").read_text())
    layout["samples"] = [SAMPLE, sample]
    config = yaml.safe_load(study.config_path.read_text())
    config["samples"] = [SAMPLE, sample]
    write_config(study.config_path, config, layout=layout)


def test_each_sample_counts_inside_its_own_loci_regions(tmp_path: Path) -> None:
    """HG003's loci regions start after the SNP at 1020 that HG002's hold: its
    strata must not count it."""
    study = write_v3_study(tmp_path)
    add_sample(study, "HG003", loci_bed="chr1\t1040\t1200\n")

    build(study)

    strata = read_table(study, "small_variant_strata")

    def snp_all(sample: str) -> dict[str, str]:
        (row,) = rows_where(
            strata, sample_id=sample, caller="gatk", coverage="300.0", variant_type="SNP",
            stratum="ALL",
        )
        return row

    assert snp_all(SAMPLE)["truth_tp"] == "1"
    assert snp_all("HG003")["truth_tp"] == "0"
    assert read_manifest(study)["loci"]["HG003"]["regions_bed"]["path"] == str(
        study.root / "source" / "HG003.bed"
    )


def test_loci_manifests_of_v2_v3_v4_and_v5_are_all_read(tmp_path: Path) -> None:
    """Loci built before pvc keep their v2 or v3 manifest, each read as written."""
    from snp_pipeline.ssr_benchmark import InputLedger, read_sample_loci

    study = write_study(tmp_path)
    arguments = dict(
        data_root=study.root / "data",
        loci_directory=Path("hipstr_loci"),
        regions_bed=study.root / "source" / "HG002.bed",
    )
    v2 = read_sample_loci(SAMPLE, ledger=InputLedger(), **arguments)
    assert v2.provenance["repeat_catalog"]["sha256"] == "c" * 64

    write_v3_loci_manifest(study)
    v3 = read_sample_loci(SAMPLE, ledger=InputLedger(), **arguments)
    assert [locus.locus_id for locus in v3.loci] == [locus.locus_id for locus in v2.loci]
    assert "repeat_catalog" not in v3.provenance
    assert v3.provenance["type_regions_tool"] == "exp_binary type-regions"
    assert v3.provenance["type_regions_window_bp"] == 100000

    write_v4_loci_manifest(study)
    v4 = read_sample_loci(SAMPLE, ledger=InputLedger(), **arguments)
    assert [locus.locus_id for locus in v4.loci] == [locus.locus_id for locus in v2.loci]
    assert v4.provenance["repeat_catalog"]["sha256"] == V4_CATALOG["sha256"]
    assert v4.provenance["type_regions_tool"] == "pvc type-regions"
    assert "type_regions_window_bp" not in v4.provenance

    # v5: pvc dev type-regions (04077a95), with the bundle cap among its thresholds.
    def to_v5(payload: dict) -> None:
        payload["schema_version"] = "hipstr-loci-v5"
        payload["type_regions"] = {
            "tool": "pvc dev type-regions",
            "header": {"tool": "pvc dev type-regions", "max_str_bundle_len": "100"},
        }

    edit_json(study.loci_dir / f"{SAMPLE}.loci_manifest.json", to_v5)
    v5 = read_sample_loci(SAMPLE, ledger=InputLedger(), **arguments)
    assert [locus.locus_id for locus in v5.loci] == [locus.locus_id for locus in v2.loci]
    assert v5.provenance["repeat_catalog"]["sha256"] == V4_CATALOG["sha256"]
    assert v5.provenance["type_regions_tool"] == "pvc dev type-regions"

    edit_json(
        study.loci_dir / f"{SAMPLE}.loci_manifest.json",
        lambda payload: payload.update(schema_version="hipstr-loci-v1"),
    )
    with pytest.raises(InputValidationError) as error:
        read_sample_loci(SAMPLE, ledger=InputLedger(), **arguments)
    assert error.value.code == "SSR_LOCI_MANIFEST_UNSUPPORTED"


def test_hap_py_records_are_restricted_by_their_ref_span_as_bcftools_view_r_does() -> None:
    """A record is in the regions when any base of its REF is: a deletion that
    starts before an interval and reaches into it is kept, one that ends at
    its first base is not; a record on another contig is not."""
    from snp_pipeline.benchmark.stratifications import BedInterval
    from snp_pipeline.benchmark.vcf_regions import index_by_chromosome
    from snp_pipeline.ssr_benchmark import happy_records_in_regions

    def record(chrom: str, pos: int, ref: str):
        return parse_happy_vcf(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n"
            f"{chrom}\t{pos}\t.\t{ref}\t{ref[0]}\t.\t.\t.\tGT:BD:BVT\t0/1:FN:INDEL\t./.:.:NOCALL\n",
            source="r",
        )[0]

    index = index_by_chromosome([BedInterval("chr1", 100, 200)])
    inside = record("chr1", 150, "AC")
    reaching_in = record("chr1", 98, "ACGT")  # bases 97..100, 0-based: touches 100
    ending_before = record("chr1", 98, "AC")  # bases 97..98: before 100
    after = record("chr1", 201, "AC")  # base 200, 0-based: the interval's end
    other_contig = record("chr2", 150, "AC")

    kept = happy_records_in_regions(
        [inside, reaching_in, ending_before, after, other_contig], index
    )

    assert kept == [inside, reaching_in]
