"""The hap.py comparison stage with the real hap.py, from its image pinned by digest.

Skipped unless ``SNP_PIPELINE_TEST_HAPPY_IMAGE`` names the image by digest
(``docker.io/jmcdani20/hap.py@sha256:0812d37e...``, already pulled) and podman
and bcftools are on PATH, as ``tests/test_happy_integration.py`` is without
``HAPPY_BIN``. Its containers are named ``<prefix>-<random>``, the prefix
``SNP_PIPELINE_TEST_CONTAINER_PREFIX`` or ``pop-happy-test``.

One short reference written here holds, at separate places, the window of
position 9809 of a simulated cohort (``TTGCTAACATC``: the truth an insertion of
A after the T and a deletion of the C, the call a C>A SNP -- the same
haplotype) and the other cases hap.py v0.3.12 was checked on.
"""

from __future__ import annotations

import csv
import gzip
import json
import os
import random
import re
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

from snp_pipeline import pop_happy
from snp_pipeline.population import load_population_config, write_canonical_normalized_vcf

IMAGE = os.environ.get("SNP_PIPELINE_TEST_HAPPY_IMAGE", "")
_BY_DIGEST = re.compile(r"^(?P<repository>[^@\s]+)@(?P<digest>sha256:[0-9a-f]{64})$")
EXPECTED_VERSION = "RTG Tools 3.10.1"
CONTAINER_PREFIX = os.environ.get("SNP_PIPELINE_TEST_CONTAINER_PREFIX", "pop-happy-test")

if not IMAGE:
    pytestmark = pytest.mark.skip(
        reason="Set SNP_PIPELINE_TEST_HAPPY_IMAGE to hap.py's image by digest to run hap.py."
    )
elif not _BY_DIGEST.fullmatch(IMAGE):
    pytestmark = pytest.mark.skip(
        reason=f"SNP_PIPELINE_TEST_HAPPY_IMAGE must name the image by digest, not {IMAGE!r}."
    )
elif shutil.which("podman") is None or shutil.which("bcftools") is None:
    pytestmark = pytest.mark.skip(reason="hap.py's stage needs podman and bcftools on PATH.")

LENGTH = 9000
# regions.bed ends here: a truth record beyond it is read outside the regions (UNK).
REGIONS_END = 8500
# The bases around position 9809 of indels-repeticiones.r1, 9800 to 9820; here
# its T falls on 301.
WINDOW = "GTTATTTGCTAACATCGGCCT"
WINDOW_START = 292
SAMPLES = ("S1", "S2")


def _reference() -> str:
    rng = random.Random(9809)
    bases = [rng.choice("ACGT") for _ in range(LENGTH)]
    bases[WINDOW_START - 1 : WINDOW_START - 1 + len(WINDOW)] = list(WINDOW)
    return "".join(bases)


def _reference_like(length: int, *, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _other(base: str, avoid: str = "") -> str:
    return next(b for b in "ACGT" if b != base and b not in avoid)


HEADER = (
    "##fileformat=VCFv4.2\n"
    f"##contig=<ID=chr1,length={LENGTH}>\n"
    '##FILTER=<ID=MONOALLELIC,Description="One ALT GLnexus could not merge">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Structural variant type">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
    '##ALT=<ID=INS,Description="Insertion">\n'
    '##ALT=<ID=DUP:TANDEM,Description="Tandem duplication">\n'
)


def _bgzipped(path: Path, samples: list[str], records: list[str]) -> Path:
    plain = path.with_name(path.name.removesuffix(".gz"))
    plain.write_text(
        HEADER
        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(samples)
        + "\n"
        + "".join(f"{record}\n" for record in records),
        encoding="utf-8",
    )
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(path), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-t", "-f", str(path)], check=True)
    plain.unlink()
    return path


def _study(root: Path) -> tuple[Path, dict[str, object]]:
    sequence = _reference()

    def base(pos: int) -> str:
        return sequence[pos - 1]

    def bases(pos: int, length: int) -> str:
        return sequence[pos - 1 : pos - 1 + length]

    assert bases(301, 4) == "TAAC"
    case = {
        "am": (600, base(600), _other(base(600))),
        "lm": (900, base(900), _other(base(900)), _other(base(900), avoid=_other(base(900)))),
        "no_call": (1200, base(1200), _other(base(1200))),
        "deletion": (1800, bases(1800, 61), base(1800)),
        "star": (1820, base(1820), _other(base(1820))),
        "hom_ref": (2700, base(2700), _other(base(2700))),
        "query_no_call": (2100, base(2100), _other(base(2100))),
        "query_only": (2400, base(2400), _other(base(2400))),
        "symbolic_insertion": (2500, base(2500), "<INS>"),
        "symbolic_duplication": (2550, base(2550), "<DUP:TANDEM>"),
        # Explicit structural variants at vcfeval's limit, as gps writes them up
        # to 1000 bp: an allele of 1000 bases is evaluated, one of 1001 is not.
        "deletion_1000": (3000, bases(3000, 1001), base(3000)),
        "insertion_1000": (4200, base(4200), base(4200) + _reference_like(1000, seed=3)),
        "tandem_duplication_1000": (4500, base(4500), base(4500) + bases(4501, 1000)),
        "deletion_999": (5700, bases(5700, 1000), base(5700)),
        "tandem_duplication_999": (6900, base(6900), base(6900) + bases(6901, 999)),
        # Symbolic alleles the sample does not carry: kept, read by hap.py (N).
        "symbolic_hom_ref": (8000, base(8000), "<INS>"),
        "symbolic_with_star": (8100, base(8100), "<INS>,*"),
        "outside_regions": (8800, base(8800), _other(base(8800))),
        # A right call GLnexus writes on a MONOALLELIC record, ./. for S2.
        "monoallelic": (7500, bases(7500, 4), base(7500)),
    }
    study = root / "study"
    for directory in ("config", "ref", "truth", "bams", "out/callers/freebayes"):
        (study / directory).mkdir(parents=True, exist_ok=True)
    fasta = study / "ref" / "reference.fa"
    fasta.write_text(
        ">chr1\n" + "".join(sequence[i : i + 60] + "\n" for i in range(0, LENGTH, 60)),
        encoding="utf-8",
    )
    (study / "ref" / "reference.fa.fai").write_text(f"chr1\t{LENGTH}\t6\t60\t61\n")
    (study / "ref" / "regions.bed").write_text(f"chr1\t0\t{REGIONS_END}\n")

    def record(pos: int, ref: str, alt: str, genotype: str, info: str = ".") -> str:
        return f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\tGT\t{genotype}"

    am, lm, no_call = case["am"], case["lm"], case["no_call"]
    deletion, star, hom_ref = case["deletion"], case["star"], case["hom_ref"]
    _bgzipped(
        study / "truth" / "S1.vcf.gz",
        ["S1"],
        [
            # The window of 9809: an insertion of A after the T, a deletion of the C.
            record(301, "T", "TA", "1|0"),
            record(303, "AC", "A", "1|0"),
            record(am[0], am[1], am[2], "0|1"),
            record(lm[0], lm[1], lm[2], "0|1"),
            record(no_call[0], no_call[1], no_call[2], "0|1"),
            # A deletion (a structural record), and a record inside it the
            # deleted copy carries as *.
            record(deletion[0], deletion[1], deletion[2], "1|0", "SVTYPE=DEL"),
            record(star[0], star[1], f"{star[2]},*", "2|0"),
            # Large structural variants gps writes symbolic, which hap.py rejects
            # ("Invalid allele"): the stage leaves them out of the truth it gives it.
            record(*case["symbolic_insertion"], "1|0", "SVTYPE=INS"),
            record(*case["symbolic_duplication"], "0|1", "SVTYPE=DUP;END=2600"),
            record(hom_ref[0], hom_ref[1], hom_ref[2], "0|0"),
            record(*case["deletion_1000"], "1|0", "SVTYPE=DEL"),
            record(*case["insertion_1000"], "0|1", "SVTYPE=INS"),
            record(*case["tandem_duplication_1000"], "1|0", "SVTYPE=DUP"),
            record(*case["deletion_999"], "0|1", "SVTYPE=DEL"),
            record(*case["tandem_duplication_999"], "1|0", "SVTYPE=DUP"),
            record(*case["monoallelic"], "1|1"),
            record(*case["symbolic_hom_ref"], "0|0", "SVTYPE=INS"),
            record(*case["symbolic_with_star"], "2|0", "SVTYPE=INS"),
            record(*case["outside_regions"], "0|1"),
        ],
    )
    # The control with no variants: a truth with no record at all.
    _bgzipped(study / "truth" / "S2.vcf.gz", ["S2"], [])
    q_no_call, q_only = case["query_no_call"], case["query_only"]

    def call(pos: int, ref: str, alt: str, s1: str, s2: str, filter_: str = "PASS") -> str:
        return f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\t{filter_}\t.\tGT\t{s1}\t{s2}"

    _bgzipped(
        study / "out" / "callers" / "freebayes" / "raw.vcf.gz",
        list(SAMPLES),
        [
            call(304, "C", "A", "0/1", "0/0"),
            call(am[0], am[1], am[2], "1/1", "0/0"),
            call(lm[0], lm[1], lm[3], "0/1", "0/0"),
            call(no_call[0], no_call[1], no_call[2], "./.", "0/0"),
            call(deletion[0], deletion[1], deletion[2], "0/1", "0/0"),
            call(q_no_call[0], q_no_call[1], q_no_call[2], "./.", "0/0"),
            call(q_only[0], q_only[1], q_only[2], "0/0", "0/1"),
            call(*case["monoallelic"], "1/1", "./.", filter_="MONOALLELIC"),
        ],
    )
    # DeepVariant + GLnexus's run: the same call, under the label that accepts
    # MONOALLELIC in this config.
    deepvariant = study / "out" / "callers" / "deepvariant_glnexus"
    deepvariant.mkdir(parents=True)
    for name in ("raw.vcf.gz", "raw.vcf.gz.tbi"):
        shutil.copy(study / "out" / "callers" / "freebayes" / name, deepvariant / name)
    rows = ["sample_id\tpopulation\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index"]
    for sample in SAMPLES:
        for name in (f"{sample}.bam", f"{sample}.bam.bai"):
            (study / "bams" / name).write_text("x\n")
        rows.append(
            f"{sample}\tP1\tbams/{sample}.bam\tbams/{sample}.bam.bai\ttruth/{sample}.vcf.gz\t"
            f"truth/{sample}.vcf.gz.tbi"
        )
    (study / "config" / "samples.tsv").write_text("\n".join(rows) + "\n")
    match = _BY_DIGEST.fullmatch(IMAGE)
    assert match is not None
    raw = {
        "benchmark": {"id": "k7_integration"},
        "reference": {"fasta": "ref/reference.fa", "fai": "ref/reference.fa.fai"},
        "regions": {"bed": "ref/regions.bed"},
        "inputs": {"sample_table": "config/samples.tsv"},
        "outputs": {"root": "out"},
        "runtime": {"max_total_threads": 2},
        "comparison": {
            "happy": {
                "image": {
                    "repository": match["repository"],
                    "tag": "v0.3.12",
                    "digest": match["digest"],
                    "expected_version": EXPECTED_VERSION,
                },
                "memory_gb": 1,
            },
            "accepted_filters": {"deepvariant_glnexus": ["MONOALLELIC"]},
        },
    }
    config = study / "config" / "pop.yaml"
    config.write_text(yaml.safe_dump(raw), encoding="utf-8")
    return config, case


def _containers_left() -> list[str]:
    result = subprocess.run(
        ["podman", "ps", "-a", "--format", "{{.Names}}", "--filter", f"name={CONTAINER_PREFIX}"],
        check=True,
        capture_output=True,
        text=True,
    )
    return result.stdout.split()


def _carried(vcf: Path, sample: str, start: int, end: int) -> set[tuple[int, str, str]]:
    """The (POS, REF, ALT) of each record ``sample`` carries in [start, end]."""
    alleles = set()
    with gzip.open(vcf, "rt", encoding="utf-8") as handle:
        columns: list[str] = []
        for line in handle:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                columns = fields
                continue
            pos = int(fields[1])
            genotype = fields[columns.index(sample)].split(":")[0]
            if start <= pos <= end and any(a not in ("0", ".") for a in re.split("[/|]", genotype)):
                alleles.add((pos, fields[3], fields[4]))
    return alleles


@pytest.fixture(scope="module")
def compared(tmp_path_factory: pytest.TempPathFactory):
    root = tmp_path_factory.mktemp("pop_happy_integration")
    config_path, case = _study(root)
    config = load_population_config(config_path)
    result = pop_happy.run_pop_happy_comparison(
        config, caller="freebayes", container_name_prefix=CONTAINER_PREFIX
    )
    with result.table.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return config, case, result, rows


@pytest.fixture(scope="module")
def compared_deepvariant(compared):
    """The same call compared as deepvariant_glnexus's, which accepts MONOALLELIC."""
    config = compared[0]
    result = pop_happy.run_pop_happy_comparison(
        config, caller="deepvariant_glnexus", container_name_prefix=CONTAINER_PREFIX
    )
    with result.table.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return result, rows


def _rows(rows, *, sample: str, side: str, pos: int) -> list[tuple[str, str]]:
    return [
        (row["decision"], row["match"])
        for row in rows
        if row["sample_id"] == sample and row["side"] == side and row["pos"] == str(pos)
    ]


def test_the_window_of_9809_is_one_call_written_two_ways(compared) -> None:
    """The case that can fail: the comparison of the toolkit counts it as three
    errors; hap.py finds the two truth records and the call SNP, one superlocus."""
    config, _, _, rows = compared

    assert _rows(rows, sample="S1", side="truth", pos=301) == [("TP", "gm")]
    assert _rows(rows, sample="S1", side="truth", pos=303) == [("TP", "gm")]
    assert _rows(rows, sample="S1", side="query", pos=304) == [("TP", "gm")]
    window = {row["superlocus"] for row in rows if row["pos"] in {"301", "303", "304"}}
    assert len(window) == 1 and window != {"."}


def test_the_window_of_9809_is_spelled_differently_once_normalized(compared, tmp_path) -> None:
    """The input really writes the change two ways: normalized as the toolkit
    normalizes (left-aligned, split, atomized), the truth and the call still
    carry different alleles in the window, so only a comparison of sequences
    finds them equal."""
    config, _, _, _ = compared
    study = config.project_root
    split = tmp_path / "call_S1.vcf.gz"
    subprocess.run(
        [
            "bcftools",
            "view",
            "-s",
            "S1",
            "-Oz",
            "-o",
            str(split),
            str(study / "out" / "callers" / "freebayes" / "raw.vcf.gz"),
        ],
        check=True,
    )
    subprocess.run(["bcftools", "index", "-t", str(split)], check=True)
    normalized = {}
    for name, raw in (("truth", study / "truth" / "S1.vcf.gz"), ("call", split)):
        output = tmp_path / f"{name}.normalized.vcf.gz"
        write_canonical_normalized_vcf(config, raw_vcf=raw, output_vcf=output, force=True)
        normalized[name] = _carried(output, "S1", 295, 310)

    assert normalized["truth"] == {(301, "T", "TA"), (303, "AC", "A")}
    assert normalized["call"] == {(304, "C", "A")}
    assert normalized["truth"] != normalized["call"]


def test_a_wrong_genotype_and_a_wrong_allele_stay_errors(compared) -> None:
    _, case, _, rows = compared

    assert _rows(rows, sample="S1", side="truth", pos=case["am"][0]) == [("FN", "am")]
    assert _rows(rows, sample="S1", side="query", pos=case["am"][0]) == [("FP", "am")]
    assert _rows(rows, sample="S1", side="truth", pos=case["lm"][0]) == [("FN", "lm")]
    assert _rows(rows, sample="S1", side="query", pos=case["lm"][0]) == [("FP", "lm")]


def test_on_a_shared_line_each_row_s_genotype_indexes_both_sides_alleles(compared) -> None:
    """Truth and call alleles differ at one position: hap.py writes one line
    whose ALT holds both, and each row's genotype says which its side carries."""
    _, case, _, rows = compared
    pos, ref, truth_allele, call_allele = case["lm"]

    shared = [row for row in rows if row["sample_id"] == "S1" and row["pos"] == str(pos)]
    assert len(shared) == 2
    assert shared[0]["alt"] == shared[1]["alt"]
    assert sorted(shared[0]["alt"].split(",")) == sorted([truth_allele, call_allele])

    def carried(row: dict[str, str]) -> set[str]:
        alleles = [row["ref"], *row["alt"].split(",")]
        return {alleles[int(a)] for a in re.split("[/|]", row["genotype"])} - {ref}

    by_side = {row["side"]: carried(row) for row in shared}
    assert by_side == {"truth": {truth_allele}, "query": {call_allele}}


def test_an_allele_over_1000_bases_is_not_evaluated_and_not_required(compared) -> None:
    """vcfeval leaves N a record with an allele of 1001 bases -- gps's explicit
    structural variants of 1000 bp -- and evaluates one of 1000; the stage
    passes and counts the former."""
    _, case, result, rows = compared

    for name in ("deletion_1000", "insertion_1000", "tandem_duplication_1000"):
        assert _rows(rows, sample="S1", side="truth", pos=case[name][0]) == [("N", ".")], name
    for name in ("deletion_999", "tandem_duplication_999"):
        assert _rows(rows, sample="S1", side="truth", pos=case[name][0]) == [("FN", ".")], name
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["samples"]["S1"]["truth_records_not_required"]["by_reason"] == {
        "allele_longer_than_1000_bases": 3
    }


def test_a_truth_record_outside_the_regions_is_read_unk(compared) -> None:
    _, case, _, rows = compared

    assert _rows(rows, sample="S1", side="truth", pos=case["outside_regions"][0]) == [("UNK", ".")]


def test_a_missing_genotype_is_a_false_negative_and_a_no_call_row(compared) -> None:
    _, case, _, rows = compared

    assert _rows(rows, sample="S1", side="truth", pos=case["no_call"][0]) == [("FN", ".")]
    assert _rows(rows, sample="S1", side="query", pos=case["no_call"][0]) == [("no_call", ".")]
    assert _rows(rows, sample="S1", side="query", pos=case["query_no_call"][0]) == [
        ("no_call", ".")
    ]


def test_a_record_carried_only_as_a_star_is_not_evaluated(compared) -> None:
    """hap.py decides N a truth record the sample carries only as *, whether or
    not the deletion that makes it * is found; the check of the truth rows
    therefore leaves it out, and the stage passes."""
    _, case, _, rows = compared

    assert _rows(rows, sample="S1", side="truth", pos=case["star"][0]) == [("N", ".")]
    assert _rows(rows, sample="S1", side="truth", pos=case["deletion"][0]) == [("TP", "gm")]
    assert _rows(rows, sample="S1", side="truth", pos=case["hom_ref"][0]) == [("N", ".")]


def test_a_symbolic_allele_the_sample_does_not_carry_is_kept(compared) -> None:
    """<INS> with 0|0, and <INS>,* carried as *: hap.py reads them (N)."""
    _, case, result, rows = compared

    for name in ("symbolic_hom_ref", "symbolic_with_star"):
        assert _rows(rows, sample="S1", side="truth", pos=case[name][0]) == [("N", ".")], name


def test_a_carried_symbolic_allele_is_left_out_of_hap_py_s_truth(compared) -> None:
    """A sample carrying <INS> or <DUP:TANDEM> passes the stage: those records are
    dropped from the truth hap.py is given, so they have no row, and the manifest
    counts them."""
    _, case, result, rows = compared

    for name in ("symbolic_insertion", "symbolic_duplication"):
        assert [row for row in rows if row["pos"] == str(case[name][0])] == []
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["samples"]["S1"]["truth_records_dropped"]["by_carried_symbolic_allele"] == {
        "<DUP:TANDEM>": 1,
        "<INS>": 1,
    }
    assert manifest["samples"]["S2"]["truth_records_dropped"]["count"] == 0


def test_a_truth_with_no_record_gives_only_call_rows(compared) -> None:
    _, case, result, rows = compared

    s2 = [row for row in rows if row["sample_id"] == "S2"]
    assert {row["side"] for row in s2} == {"query"}
    assert _rows(rows, sample="S2", side="query", pos=case["query_only"][0]) == [("FP", ".")]


QUIET_SAMPLES = ("Q1", "Q2", "Q3", "Q4")


def _quiet_study(root: Path) -> tuple[Path, dict[str, int]]:
    """A control-like study: hap.py v0.3.12 fails (vcfeval: "no sequence names in
    common") on Q1, whose truth hap.py is given has no record -- its only one is
    carried symbolic -- and whose call carries nothing but REF, missing alleles
    and *. Q2 has a 0/1 SNP; Q3 only a truth record it does not carry; Q4 only a
    call allele of 1001 bases, which vcfeval does not evaluate: hap.py runs on
    those three."""
    config, _ = _study(root)
    study = config.parent.parent
    sequence = _reference()
    snp, no_call, star, long_deletion = 600, 1200, 1820, 3000
    _bgzipped(
        study / "truth" / "Q1.vcf.gz",
        ["Q1"],
        [f"chr1\t2500\t.\t{sequence[2499]}\t<INS>\t.\tPASS\tSVTYPE=INS\tGT\t1|0"],
    )
    _bgzipped(
        study / "truth" / "Q2.vcf.gz",
        ["Q2"],
        [f"chr1\t{snp}\t.\t{sequence[snp - 1]}\t{_other(sequence[snp - 1])}\t.\tPASS\t.\tGT\t0|1"],
    )
    _bgzipped(
        study / "truth" / "Q3.vcf.gz",
        ["Q3"],
        [f"chr1\t{snp}\t.\t{sequence[snp - 1]}\t{_other(sequence[snp - 1])}\t.\tPASS\t.\tGT\t0|0"],
    )
    _bgzipped(study / "truth" / "Q4.vcf.gz", ["Q4"], [])

    def call(pos: int, ref: str, alt: str, genotypes: str) -> str:
        return f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t{genotypes}"

    snp_ref, snp_alt = sequence[snp - 1], _other(sequence[snp - 1])
    star_ref = sequence[star - 1]
    _bgzipped(
        study / "out" / "callers" / "freebayes" / "raw.vcf.gz",
        list(QUIET_SAMPLES),
        [
            call(snp, snp_ref, snp_alt, "0/0\t0/1\t0/0\t0/0"),
            call(
                no_call, sequence[no_call - 1], _other(sequence[no_call - 1]), "./.\t0/0\t0/0\t0/0"
            ),
            call(star, star_ref, f"{_other(star_ref)},*", "0/2\t0/0\t0/0\t0/0"),
            call(
                long_deletion,
                sequence[long_deletion - 1 : long_deletion + 1000],
                sequence[long_deletion - 1],
                "0/0\t0/0\t0/0\t0/1",
            ),
        ],
    )
    rows = ["sample_id\tpopulation\tbam\tbam_index\ttruth_vcf\ttruth_vcf_index"]
    for sample in QUIET_SAMPLES:
        for name in (f"{sample}.bam", f"{sample}.bam.bai"):
            (study / "bams" / name).write_text("x\n")
        rows.append(
            f"{sample}\tP1\tbams/{sample}.bam\tbams/{sample}.bam.bai\ttruth/{sample}.vcf.gz\t"
            f"truth/{sample}.vcf.gz.tbi"
        )
    (study / "config" / "samples.tsv").write_text("\n".join(rows) + "\n")
    return config, {"snp": snp, "no_call": no_call, "star": star, "long_deletion": long_deletion}


def test_a_sample_with_nothing_for_vcfeval_is_not_given_to_hap_py(tmp_path_factory) -> None:
    """Without the stage leaving Q1 out, hap.py exits 1 on it and the stage fails
    (IBS_HAPPY_FAILED). With it, Q1 has its no-call row and nothing of hap.py's,
    and the other three samples have hap.py's rows."""
    config_path, pos = _quiet_study(tmp_path_factory.mktemp("pop_happy_quiet"))
    config = load_population_config(config_path)

    result = pop_happy.run_pop_happy_comparison(
        config, caller="freebayes", container_name_prefix=CONTAINER_PREFIX
    )

    with result.table.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    by_sample = {
        sample: sorted(
            (row["side"], int(row["pos"]), row["decision"])
            for row in rows
            if row["sample_id"] == sample
        )
        for sample in QUIET_SAMPLES
    }
    assert by_sample["Q1"] == [("query", pos["no_call"], "no_call")]
    assert by_sample["Q2"] == [("query", pos["snp"], "TP"), ("truth", pos["snp"], "TP")]
    assert by_sample["Q3"] == [("truth", pos["snp"], "N")]
    # hap.py left-aligns the call's deletion before vcfeval leaves it N.
    assert [(side, decision) for side, _, decision in by_sample["Q4"]] == [("query", "N")]
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["samples"]["Q1"]["happy_command"] is None
    assert manifest["samples"]["Q1"]["happy_not_run"]["reason"] == "nothing_for_vcfeval"
    for sample in ("Q2", "Q3", "Q4"):
        assert manifest["samples"][sample]["happy_not_run"] is None
        assert (result.output_dir / "happy" / f"{sample}.vcf.gz").is_file()
    assert not list((result.output_dir / "happy").glob("Q1*"))
    assert _containers_left() == []


def test_the_image_is_measured_and_no_container_is_left(compared) -> None:
    config, _, result, _ = compared

    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["image"]["tool_version"] == EXPECTED_VERSION
    assert manifest["image"]["container_image_digest"] == manifest["image"]["digest"]
    assert (config.project_root / "out" / "truth" / "happy_reference.sdf" / "done").exists()
    written = {path.name for path in (result.output_dir / "happy").iterdir()}
    for sample in SAMPLES:
        assert {f"{sample}{suffix}" for suffix in (".log", ".summary.csv", ".vcf.gz")} <= written
    assert _containers_left() == []


def test_a_right_call_on_a_monoallelic_record_is_found_when_its_caller_accepts_it(
    compared_deepvariant,
) -> None:
    """The case that can fail: read as unfiltered, the MONOALLELIC deletion is
    hap.py's TP for the truth record and for the call."""
    result, rows = compared_deepvariant
    pos = 7500

    assert _rows(rows, sample="S1", side="truth", pos=pos) == [("TP", "gm")]
    assert _rows(rows, sample="S1", side="query", pos=pos) == [("TP", "gm")]
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["pass_filters"] == "PASS,.,MONOALLELIC"
    assert manifest["accepted_filters"] == ["MONOALLELIC"]


def test_a_caller_without_the_list_still_leaves_the_monoallelic_record_out(compared) -> None:
    """freebayes, given the same VCF with no accepted filter: the truth record is
    missed and the call has no row."""
    _, _, result, rows = compared
    pos = 7500

    assert _rows(rows, sample="S1", side="truth", pos=pos) == [("FN", ".")]
    assert _rows(rows, sample="S1", side="query", pos=pos) == []
    assert _rows(rows, sample="S2", side="query", pos=pos) == []
    manifest = json.loads(result.manifest.read_text(encoding="utf-8"))
    assert manifest["pass_filters"] == "PASS,."


def test_a_missing_genotype_on_an_accepted_record_is_no_no_call_row(compared_deepvariant) -> None:
    """S2's ./. on the accepted MONOALLELIC record gives no no-call row; S1's ./.
    on records whose FILTER is PASS still does."""
    _, rows = compared_deepvariant

    assert _rows(rows, sample="S2", side="query", pos=7500) == []
    assert sorted(int(row["pos"]) for row in rows if row["decision"] == "no_call") == [1200, 2100]
    assert _containers_left() == []


GATK = "gatk_combinegvcfs_single_bed"
AD_WARNING = "too many AD fields"


@pytest.fixture(scope="module")
def compared_gatk(tmp_path_factory: pytest.TempPathFactory):
    """A GATK call with AD on a star record, the record of the diagnosis.

    GenotypeGVCFs writes ``G>*,C`` with ``AD`` ``0,12,0`` (exogamas.coverage-10.r1,
    P1_09). hap.py v0.3.12 drops the ``*`` and keeps AD's value for it: it warns
    "too many AD fields ... max_ad = 2 retrieved: 3" and writes past its buffer,
    which sometimes aborts it. The warning is written every time; the abort is
    chance, so nothing here depends on it. What each sample's call held when
    hap.py was given it is read as the stage hands it over.
    """
    root = tmp_path_factory.mktemp("pop_happy_gatk")
    config_path, _ = _study(root)
    study = config_path.parent.parent
    sequence = _reference()
    star = next(pos for pos in range(1400, 1500) if sequence[pos - 1] == "G")
    assert sequence[303] == "C"
    call = study / "out" / "callers" / GATK / "raw.vcf.gz"
    call.parent.mkdir(parents=True)
    plain = call.with_name("raw.vcf")
    plain.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chr1,length={LENGTH}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "chr1\t304\t.\tC\tA\t50\t.\t.\tGT:AD:DP:PL\t0/1:6,6:12:90,0,90\t0/0:12,0:12:0,36,360\n"
        f"chr1\t{star}\t.\tG\t*,C\t50\t.\t.\tGT:AD:DP:PL\t1/1:0,12,0:12:393,36,0,393,36,393"
        "\t0/2:6,0,6:12:90,90,90,0,90,90\n",
        encoding="utf-8",
    )
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(call), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-t", "-f", str(call)], check=True)
    plain.unlink()
    config = load_population_config(config_path)
    given: dict[str, str] = {}
    run_happy = pop_happy._run_happy

    def reading_the_call(command: list[str], log: Path, *, sample_id: str) -> None:
        query = config.project_root / command[command.index("-f") - 1]
        given[sample_id] = subprocess.run(
            ["bcftools", "view", str(query)], check=True, capture_output=True, text=True
        ).stdout
        run_happy(command, log, sample_id=sample_id)

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(pop_happy, "_run_happy", reading_the_call)
        result = pop_happy.run_pop_happy_comparison(
            config, caller=GATK, container_name_prefix=CONTAINER_PREFIX
        )
    with result.table.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return result, rows, given, star


def test_hap_py_is_given_each_sample_s_call_with_its_genotype_alone(compared_gatk) -> None:
    """The case that can fail: the split keeps GT:AD:DP:PL, AD included."""
    _, _, given, star = compared_gatk

    assert sorted(given) == list(SAMPLES)
    records = {
        sample: [line.split("\t") for line in text.splitlines() if not line.startswith("#")]
        for sample, text in given.items()
    }
    assert {fields[8] for lines in records.values() for fields in lines} == {"GT"}
    assert [(int(f[1]), f[4], f[9]) for f in records["S1"]] == [
        (304, "A", "0/1"),
        (star, "*,C", "1/1"),
    ]
    assert [(int(f[1]), f[9]) for f in records["S2"]] == [(304, "0/0"), (star, "0/2")]
    for text in given.values():
        assert "##FORMAT=<ID=AD" not in text


def test_hap_py_does_not_warn_of_too_many_ad_fields(compared_gatk) -> None:
    """The case that can fail: with AD, every sample's log has the warning,
    whether hap.py then aborts or not."""
    result, rows, _, star = compared_gatk

    logs = {sample: (result.output_dir / "happy" / f"{sample}.log") for sample in SAMPLES}
    for sample, log in logs.items():
        assert AD_WARNING not in log.read_text(encoding="utf-8"), sample
    # hap.py compared the call: the window of 9809 is found, S2's C is a false positive.
    assert _rows(rows, sample="S1", side="query", pos=304) == [("TP", "gm")]
    assert _rows(rows, sample="S2", side="query", pos=star) == [("FP", ".")]
    assert _containers_left() == []
