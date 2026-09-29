"""The SSR benchmark builder: its run config, its readers and one whole build.

The build runs here over a study written into ``tmp_path``: one sample, two
loci, three tools at full coverage and at 5x. bcftools is not needed -- the
normalizer is injected, and the fixture's raw VCFs are written already split,
with the origin tag `bcftools norm --old-rec-tag` would add -- so the suite
still runs on an empty tree.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import pytest
import yaml

from snp_pipeline import ssr_benchmark
from snp_pipeline.errors import ComparisonError, InputValidationError
from snp_pipeline.project_config import load_machine_config
from snp_pipeline.ssr_benchmark import (
    ORIGIN_TAG,
    build_ssr_benchmark,
    load_ssr_benchmark_config,
    normalization_command,
    parse_happy_summary,
    parse_happy_vcf,
    parse_hipstr_vcf,
    parse_vcf_records,
)
from snp_pipeline.ssr_tables import SSR_TABLES

SAMPLE = "HG002"
GT_LOCUS = "chr1:4916059-4916096:GT"
A_LOCUS = "chr1:4916151-4916160:A"
ORIGIN = "chr1|4916058|CGTGTGTGTGT|CGTGTGTGTGTGTGTGT,C"


# -- the config -------------------------------------------------------------------


def config_mapping(**overrides) -> dict:
    mapping = {
        "schema_version": "ssr-benchmark-config-v1",
        "study": {"id": "fixture_ssr", "description": "fixture"},
        "dataset": "giab_trio",
        "samples": [SAMPLE],
        "regions_field": "confident_bed",
        "truth": {"vcf_field": "truth_vcf", "label": "GIAB v4.2.1"},
        "full_coverage": {"coverage": 300, "seed": 42},
        "downsampled": {"coverages": [5], "seeds": [42]},
        "tools": {"str_genotyper": "hipstr", "small_variant_callers": ["join_per_sample", "gatk"]},
        "loci": {"directory": "hipstr_loci"},
        "genotypes": {"pass_filters": ["PASS", "."]},
        "outputs": {"directory": "ssr_benchmark"},
    }
    mapping.update(overrides)
    return mapping


def write_config(path: Path, mapping: dict) -> Path:
    path.write_text(yaml.safe_dump(mapping, sort_keys=False), encoding="utf-8")
    return path


def test_the_run_config_is_read_with_every_value_stated(tmp_path: Path) -> None:
    config = load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", config_mapping()))
    assert config.samples == (SAMPLE,)
    assert config.cells == ((300.0, 42), (5.0, 42))
    assert config.tools == ("hipstr", "join_per_sample", "gatk")
    assert config.pass_filters == frozenset({"PASS", "."})
    assert config.tables_directory == Path("ssr_benchmark/tables")


@pytest.mark.parametrize("missing", ["truth", "loci", "genotypes", "tools", "outputs"])
def test_a_missing_section_is_refused_by_name(tmp_path: Path, missing: str) -> None:
    mapping = config_mapping()
    del mapping[missing]
    with pytest.raises(InputValidationError) as error:
        load_ssr_benchmark_config(write_config(tmp_path / "c.yaml", mapping))
    assert missing in str(error.value)
    assert error.value.code == "SSR_CONFIG_INVALID"


def test_an_unknown_key_or_tool_is_refused(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError):
        load_ssr_benchmark_config(
            write_config(tmp_path / "c.yaml", config_mapping(surprise=True))
        )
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
    with pytest.raises(InputValidationError):
        load_ssr_benchmark_config(
            write_config(
                tmp_path / "c.yaml", config_mapping(full_coverage={"coverage": 200, "seed": 42})
            )
        )


def test_the_example_config_loads() -> None:
    example = Path(__file__).resolve().parents[1] / "config" / "ssr_benchmark.example.yaml"
    config = load_ssr_benchmark_config(example)
    assert config.tools[0] == "hipstr"
    assert len(config.cells) == 1 + 6 * 3


# -- readers -----------------------------------------------------------------------

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
)


def vcf_text(rows: list[str], *, sample: str = SAMPLE) -> str:
    return VCF_HEADER.format(sample=sample) + "".join(f"{row}\n" for row in rows)


def test_vcf_records_carry_their_genotype_phase_set_and_origin() -> None:
    text = vcf_text(
        [
            f"chr1\t4916058\t.\tCGTGTGTGTGT\tC\t50\tPASS\tDP=3;{ORIGIN_TAG}={ORIGIN}|1"
            "\tGT:PS\t1/0:.",
            "chr1\t4916080\t.\tT\tTGT\t50\t.\tDP=3\tGT:PS\t0|1:77",
        ]
    )
    first, second = parse_vcf_records(text, sample_id=SAMPLE, source="fixture")
    assert first.alleles == (1, 0)
    assert first.origin == ORIGIN
    assert first.phased is False
    assert second.phase_set == "77"
    assert second.phased is True
    assert second.origin is None
    assert second.filter_value == "."


def test_a_vcf_for_another_sample_is_refused() -> None:
    with pytest.raises(InputValidationError) as error:
        parse_vcf_records(vcf_text([], sample="HG003"), sample_id=SAMPLE, source="fixture")
    assert error.value.code == "SSR_VCF_SAMPLE_MISMATCH"


def test_hipstr_records_are_keyed_by_their_locus_id() -> None:
    text = vcf_text(
        [
            f"chr1\t4916059\t{GT_LOCUS}\t{'GT' * 19}\t{'GT' * 14},{'GT' * 22}\t.\t.\t"
            "START=4916059;END=4916096;PERIOD=2\tGT:GB:Q:FILTER\t1|2:-10|6:1:PASS",
        ]
    )
    calls = parse_hipstr_vcf(text, sample_id=SAMPLE, source="fixture")
    call = calls[GT_LOCUS]
    assert (call.info_start, call.info_end, call.gb, call.sample_filter) == (
        4916059,
        4916096,
        "-10|6",
        "PASS",
    )


def test_hap_py_records_carry_both_decisions() -> None:
    text = (
        "##fileformat=VCFv4.1\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n"
        "chr1\t10\t.\tA\tG\t.\t.\tBS=1\tGT:BD:BVT\t0/1:FN:SNP\t./.:.:NOCALL\n"
    )
    (record,) = parse_happy_vcf(text, source="fixture")
    assert (record.truth_decision, record.truth_type) == ("FN", "SNP")
    assert (record.query_decision, record.query_type) == (".", "NOCALL")


def test_the_hap_py_summary_is_read_from_its_all_rows() -> None:
    text = (
        "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK\n"
        "INDEL,ALL,3,2,1,4,1,1\n"
        "INDEL,PASS,3,1,2,1,0,0\n"
        "SNP,ALL,1,1,0,1,0,0\n"
    )
    summary = parse_happy_summary(text, source="fixture")
    assert summary["INDEL"].truth_fn == 1
    assert summary["INDEL"].query_tp == 2
    assert summary["INDEL"].query_unk == 1


def test_the_normalization_is_the_caller_runners_plus_the_origin_tag() -> None:
    command = normalization_command(Path("raw.vcf.gz"), reference=Path("ref.fa"))
    assert command[:6] == ["bcftools", "norm", "--fasta-ref", "ref.fa", "--multiallelics", "-any"]
    assert command[command.index("--old-rec-tag") + 1] == ORIGIN_TAG


# -- a whole build ------------------------------------------------------------------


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


TYPED_REGIONS = (
    "## tool: pop_var_caller type-regions\n"
    "#chrom\tstart\tend\tkind\tmotif\tperiod\tcopies\tpurity\tmembers\n"
    "chr1\t4916000\t4916058\tgeneric\t.\t.\t.\t.\t.\n"
    "chr1\t4916058\t4916096\tssr_locus\tGT\t2\t19.0\t1.0\t.\n"
    "chr1\t4916096\t4916150\tgeneric\t.\t.\t.\t.\t.\n"
    "chr1\t4916150\t4916160\tssr_locus\tA\t1\t10.0\t1.0\t.\n"
    "chr1\t4916160\t4916200\tgeneric\t.\t.\t.\t.\t.\n"
)
HIPSTR_REGIONS = (
    f"chr1\t4916059\t4916096\t2\t19.0\t{GT_LOCUS}\n"
    f"chr1\t4916151\t4916160\t1\t10.0\t{A_LOCUS}\n"
)
SPLIT_HET = [
    f"chr1\t4916058\t.\tCGTGTGTGTGT\tC\t50\tPASS\t{ORIGIN_TAG}={ORIGIN}|2\tGT\t1/0",
    f"chr1\t4916058\t.\tC\tCGTGTGT\t50\tPASS\t{ORIGIN_TAG}={ORIGIN}|1\tGT\t0/1",
]
SNP = "chr1\t4916020\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"
TRUTH = [SNP, *SPLIT_HET, "chr1\t4916150\t.\tC\tCA\t50\tPASS\t.\tGT\t0/1"]
CALLER_RECORDS = {
    (300.0, 42): [SNP, *SPLIT_HET],
    (5.0, 42): [SNP, "chr1\t4916058\t.\tCGTGTGTGTGT\tC\t50\tPASS\t.\tGT\t0/1"],
}
HIPSTR_RECORDS = {
    (300.0, 42): [
        f"chr1\t4916059\t{GT_LOCUS}\t{'GT' * 19}\t{'GT' * 14},{'GT' * 22}\t.\t.\t"
        "START=4916059;END=4916096;PERIOD=2\tGT:GB:FILTER\t1|2:-10|6:PASS",
        f"chr1\t4916151\t{A_LOCUS}\t{'A' * 10}\t{'A' * 11}\t.\t.\t"
        "START=4916151;END=4916160;PERIOD=1\tGT:GB:FILTER\t0|1:0|1:PASS",
    ],
    (5.0, 42): [
        f"chr1\t4916151\t{A_LOCUS}\t{'A' * 10}\t.\t.\t.\t"
        "START=4916151;END=4916160;PERIOD=1\tGT:GB:FILTER\t.:.:FLANK_ASSEMBLY_INDEL",
    ],
}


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
            return self.results / "hg002_selected_100" / tool / SAMPLE
        return self.results / "coverage_5x.seed42" / tool / SAMPLE

    def happy_prefix(self, tool: str, coverage: float) -> Path:
        if coverage == 300.0:
            return self.results / "hg002_selected_100" / "benchmark" / tool
        return self.results / "coverage_5x.seed42" / "benchmark" / SAMPLE / tool

    @property
    def tables(self) -> Path:
        return self.results / "ssr_benchmark" / "tables"


def happy_text(records: list[str]) -> str:
    rows = []
    for line in records:
        chrom, pos, _id, ref, alt, *_ = line.split("\t")
        kind = "SNP" if len(ref) == len(alt) == 1 else "INDEL"
        rows.append(
            f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\tBS=1\tGT:BD:BVT\t0/1:TP:{kind}\t0/1:TP:{kind}"
        )
    return (
        "##fileformat=VCFv4.1\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\tQUERY\n"
        + "".join(f"{row}\n" for row in rows)
    )


def happy_summary(records: list[str]) -> str:
    snp = sum(1 for line in records if len(line.split("\t")[3]) == len(line.split("\t")[4]) == 1)
    indel = len(records) - snp
    return (
        "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK\n"
        f"INDEL,ALL,{indel},{indel},0,{indel},0,0\n"
        f"SNP,ALL,{snp},{snp},0,{snp},0,0\n"
    )


def write_study(tmp_path: Path, **config_overrides) -> Study:
    root = tmp_path / "study"
    source, data, results = root / "source", root / "data", root / "results"
    bed = source / "HG002.bed"
    bed.parent.mkdir(parents=True)
    bed.write_text("chr1\t4916000\t4916200\n", encoding="utf-8")
    truth = write_gz(source / "HG002.truth.vcf.gz", vcf_text(TRUTH))
    (source / "ref.fa").write_text(">chr1\nA\n", encoding="utf-8")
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
    typed = loci_dir / f"{SAMPLE}.typed_regions.tsv"
    typed.write_text(TYPED_REGIONS, encoding="utf-8")
    regions = loci_dir / f"{SAMPLE}.hipstr_regions.tsv"
    regions.write_text(HIPSTR_REGIONS, encoding="utf-8")
    write_json(
        loci_dir / f"{SAMPLE}.loci_manifest.json",
        {
            "schema_version": "hipstr-loci-v2",
            "sample_id": SAMPLE,
            "kept": {"kind": "ssr_locus", "rows": 2, "bases": 48, "by_period": {"1": 1, "2": 1}},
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

    for coverage in (300.0, 5.0):
        seed = 42
        cell_root = results / (
            "hg002_selected_100" if coverage == 300.0 else "coverage_5x.seed42"
        )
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
                    field if index != 7 else "."
                    for index, field in enumerate(line.split("\t"))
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
                },
            )
            prefix = (
                cell_root / "benchmark" / caller
                if coverage == 300.0
                else cell_root / "benchmark" / SAMPLE / caller
            )
            write_gz(Path(f"{prefix}.vcf.gz"), happy_text(records))
            Path(f"{prefix}.summary.csv").write_text(happy_summary(records), encoding="utf-8")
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


def test_a_build_writes_every_table_with_a_sidecar_and_a_manifest(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    result = build(study)

    for spec in SSR_TABLES.values():
        path = study.tables / spec.filename
        assert path.is_file(), spec.filename
        sidecar = json.loads(Path(f"{path}.metadata.json").read_text(encoding="utf-8"))
        assert sidecar["schema_version"] == spec.schema_version
        assert sidecar["partial"] is False
    manifest = json.loads((study.tables / "ssr_build_manifest.json").read_text(encoding="utf-8"))
    assert manifest["schema_version"] == "ssr-build-manifest-v1"
    assert manifest["partial"] is False
    assert manifest["unavailable_runs"] == []
    assert manifest["rules"]["length_genotype"]["version"] == "ssr-length-genotype-v1"
    assert manifest["loci"][SAMPLE]["pop_var_caller_commit"] == "abc123"
    assert manifest["tables"]["genotypes"]["rows"] == 2 * 2 * 3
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
    assert genotype("gatk", "5.0", GT_LOCUS)["allele_1"] == "-10"
    assert genotype("gatk", "5.0", GT_LOCUS)["allele_2"] == "0"
    assert genotype("hipstr", "5.0", GT_LOCUS)["reason"] == "not_emitted"
    assert genotype("hipstr", "5.0", A_LOCUS)["reason"] == "hipstr_filtered:FLANK_ASSEMBLY_INDEL"

    concordance = read_table(study, "truth_concordance")
    (hipstr_full,) = rows_where(
        concordance, sample_id=SAMPLE, tool="hipstr", coverage="300.0", period_class="ALL"
    )
    assert hipstr_full["exact_matches"] == "2"
    (gatk_full,) = rows_where(
        concordance, sample_id=SAMPLE, tool="gatk", coverage="300.0", period_class="ALL"
    )
    assert (gatk_full["exact_matches"], gatk_full["het_called_hom"]) == ("1", "1")

    strata = read_table(study, "small_variant_strata")
    (indel_ssr,) = rows_where(
        strata,
        sample_id=SAMPLE,
        caller="gatk",
        coverage="300.0",
        variant_type="INDEL",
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
    runs = read_table(study, "input_runs")
    assert rows_where(runs, tool="gatk", coverage="5.0")[0]["status"] == "missing"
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
    run = study.run_dir("gatk", 300.0)
    write_gz(run / "normalized.vcf.gz", vcf_text([SNP]))
    with pytest.raises(ComparisonError) as error:
        build(study)
    assert error.value.code == "SSR_NORMALIZATION_MISMATCH"


def test_a_hap_py_run_over_another_query_vcf_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    prefix = study.happy_prefix("gatk", 5.0)
    runinfo = Path(f"{prefix}.runinfo.json")
    payload = json.loads(runinfo.read_text())
    payload["final_args"]["vcf2"] = "somewhere/else.vcf.gz"
    runinfo.write_text(json.dumps(payload))
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_HAPPY_INPUTS_MISMATCH"


def test_a_caller_run_over_another_bed_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    metadata_path = study.run_dir("join_per_sample", 300.0) / "run_metadata.json"
    metadata = json.loads(metadata_path.read_text())
    metadata["inputs"]["intervals_bed"]["path"] = "other.bed"
    metadata_path.write_text(json.dumps(metadata))
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_CALLER_REGIONS_MISMATCH"


def test_loci_files_that_are_not_the_ones_the_manifest_pinned_are_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    regions = study.root / "data" / "hipstr_loci" / SAMPLE / f"{SAMPLE}.hipstr_regions.tsv"
    regions.write_text(HIPSTR_REGIONS.splitlines()[0] + "\n", encoding="utf-8")
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_LOCI_CHECKSUM_MISMATCH"


def test_a_hipstr_run_over_other_loci_is_refused(tmp_path: Path) -> None:
    study = write_study(tmp_path)
    metadata_path = study.run_dir("hipstr", 5.0) / "run_metadata.json"
    metadata = json.loads(metadata_path.read_text())
    metadata["inputs"]["hipstr_regions"]["sha256"] = "0" * 64
    metadata_path.write_text(json.dumps(metadata))
    with pytest.raises(InputValidationError) as error:
        build(study)
    assert error.value.code == "SSR_HIPSTR_LOCI_MISMATCH"


def test_the_cli_reports_a_refusal_with_its_code(tmp_path: Path, capsys) -> None:
    study = write_study(tmp_path)
    missing = study.run_dir("gatk", 5.0) / "exit_status.json"
    missing.unlink()
    code = ssr_benchmark.main(
        ["--run-config", str(study.config_path), "--config", str(study.machine_path)],
        normalize=identity_normalizer,
        tool_versions={"bcftools": "bcftools fixture"},
    )
    assert code == 2
    assert "SSR_INPUT_RUNS_UNAVAILABLE" in capsys.readouterr().err
