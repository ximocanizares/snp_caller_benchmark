#!/usr/bin/env python3
"""Regenerate the ``pvc dev type-regions`` fixture the HipSTR loci tests parse.

The fixture is what the real binary writes, so the loci build's parser and
checks are tested against the tool's own output rather than against a copy of
it typed by hand. It is generated once, committed, and regenerated only when
pvc's output format changes:

    python tests/fixtures/pvc_type_regions/generate.py --pvc <checkout>/target/release/pvc

What it does, in a scratch directory it deletes afterwards:

1. writes a tiny synthetic reference (contigs ``ctgA`` and ``ctgB``, random
   bases from a fixed seed) with repeats planted at known places: an
   ssr_locus of every period 1-6, an impure one (one substituted copy), a
   satellite longer than ``max_str_len``, two tracts close enough to bundle,
   and a few on the second contig; and its ``.fai``;
2. writes ``regions.bed``, whose first interval ends inside the period-3 locus,
   so that locus straddles the BED's edge;
3. builds the reference's repeat catalog (``pvc repeat-catalog``), which
   type-regions reads beside the reference;
4. runs ``pvc dev type-regions`` over the BED, every threshold passed explicitly,
   as the loci build passes them, and once over the whole reference;
5. copies here the reference, its index, the BED, both typed-region files,
   their stderr, and ``generated_with.json``: the binary's sha256 and version,
   the catalog's sha256, the commands and the thresholds.

The catalog itself is not kept: it is a binary file whose bytes belong to the
pvc version that wrote it, and its sha256 is recorded instead.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = 20261011
LINE_BASES = 60

# The thresholds the loci build pins (config/hipstr_ssr_genotyping.example.yaml).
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

# (contig, start, tract): each tract replaces the random bases at start.
PLANTED = (
    ("ctgA", 200, "A" * 16),
    ("ctgA", 400, "AC" * 12),
    ("ctgA", 600, "TTC" * 8),
    ("ctgA", 800, "AGAT" * 7),
    ("ctgA", 1000, "GATA" * 4 + "GACA" + "GATA" * 4),
    ("ctgA", 1200, "AAGG" * 30),
    ("ctgA", 1500, "TG" * 8 + "CGTCA" + "TCA" * 7),
    ("ctgA", 1750, "AATGG" * 6),
    ("ctgA", 1900, "AGGCTA" * 5),
    ("ctgB", 300, "GT" * 10),
    ("ctgB", 600, "CTT" * 9),
)
CONTIG_LENGTHS = {"ctgA": 2100, "ctgB": 1000}
# The first interval ends at 612, inside the TTC locus at 600-624.
REGIONS_BED = "ctgA\t100\t612\nctgA\t700\t2050\nctgB\t100\t900\n"


def reference_sequences() -> dict[str, str]:
    rng = random.Random(SEED)
    sequences = {}
    for contig, length in CONTIG_LENGTHS.items():
        bases = [rng.choice("ACGT") for _ in range(length)]
        for planted_contig, start, tract in PLANTED:
            if planted_contig == contig:
                bases[start : start + len(tract)] = tract
        sequences[contig] = "".join(bases)
    return sequences


def write_reference(directory: Path) -> Path:
    """The FASTA, LINE_BASES bases a line, and its .fai, as samtools faidx writes it."""
    fasta = directory / "ref.fa"
    index_lines = []
    offset = 0
    with fasta.open("w", encoding="ascii") as handle:
        for contig, sequence in reference_sequences().items():
            header = f">{contig}\n"
            handle.write(header)
            offset += len(header)
            index_lines.append(f"{contig}\t{len(sequence)}\t{offset}\t{LINE_BASES}\t{LINE_BASES + 1}\n")
            for start in range(0, len(sequence), LINE_BASES):
                line = sequence[start : start + LINE_BASES] + "\n"
                handle.write(line)
                offset += len(line)
    Path(f"{fasta}.fai").write_text("".join(index_lines), encoding="ascii")
    return fasta


def type_regions_command(pvc: str, *, output: str, regions: str | None) -> list[str]:
    command = [pvc, "dev", "type-regions", "--reference", "ref.fa", "--output", output]
    if regions is not None:
        command += ["--regions", regions]
    for key, value in THRESHOLDS.items():
        command += [f"--{key.replace('_', '-')}", str(value)]
    return command


def sha256_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command: list[str], *, cwd: Path) -> str:
    completed = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=True)
    return completed.stderr


def generate(pvc: Path, output_dir: Path) -> dict[str, object]:
    pvc = pvc.resolve()
    with tempfile.TemporaryDirectory(prefix="pvc_type_regions.") as scratch:
        work = Path(scratch)
        write_reference(work)
        (work / "regions.bed").write_text(REGIONS_BED, encoding="ascii")
        catalog_command = [str(pvc), "repeat-catalog", "--reference", "ref.fa"]
        run(catalog_command, cwd=work)
        bed_command = type_regions_command(
            str(pvc), output="typed_regions.tsv", regions="regions.bed"
        )
        bed_stderr = run(bed_command, cwd=work)
        whole_command = type_regions_command(str(pvc), output="typed_regions.whole.tsv", regions=None)
        whole_stderr = run(whole_command, cwd=work)
        (work / "type_regions.stderr.log").write_text(bed_stderr, encoding="utf-8")
        (work / "type_regions.whole.stderr.log").write_text(whole_stderr, encoding="utf-8")
        version = subprocess.run(
            [str(pvc), "--version"], capture_output=True, text=True, check=True
        ).stdout.strip()
        record = {
            "generator": "tests/fixtures/pvc_type_regions/generate.py",
            "pvc_version": version,
            "pvc_sha256": sha256_of(pvc),
            "repeat_catalog_sha256": sha256_of(work / "ref.fa.repeats.parquet"),
            "seed": SEED,
            "thresholds": THRESHOLDS,
            # As run, with the binary named by its file name only.
            "commands": {
                "repeat_catalog": ["pvc", *catalog_command[1:]],
                "type_regions": ["pvc", *bed_command[1:]],
                "type_regions_whole": ["pvc", *whole_command[1:]],
            },
        }
        (work / "generated_with.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        output_dir.mkdir(parents=True, exist_ok=True)
        for name in (
            "ref.fa",
            "ref.fa.fai",
            "regions.bed",
            "typed_regions.tsv",
            "type_regions.stderr.log",
            "typed_regions.whole.tsv",
            "type_regions.whole.stderr.log",
            "generated_with.json",
        ):
            shutil.copyfile(work / name, output_dir / name)
    return record


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pvc", required=True, type=Path, help="The pvc binary to run.")
    parser.add_argument(
        "--output-dir", type=Path, default=HERE, help="Where to write the fixture (default: here)."
    )
    args = parser.parse_args()
    record = generate(args.pvc, args.output_dir)
    print(f"{args.output_dir}: {record['pvc_version']}, sha256 {record['pvc_sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
