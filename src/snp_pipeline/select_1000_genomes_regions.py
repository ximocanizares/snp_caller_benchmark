from __future__ import annotations

import argparse
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence


DEFAULT_REFERENCE = Path(
    "source/1000_genomes/genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
)


class SelectionError(RuntimeError):
    pass


@dataclass(frozen=True)
class AlignmentInput:
    sample_id: str
    path: Path


def run_command(command: Sequence[str], *, log_dir: Path) -> None:
    log_dir.mkdir(parents=True, exist_ok=True)
    log_path = log_dir / "commands.log"
    with log_path.open("a", encoding="utf-8") as log:
        log.write("$ " + " ".join(str(part) for part in command) + "\n")
        try:
            result = subprocess.run(
                [str(part) for part in command],
                check=False,
                capture_output=True,
                text=True,
            )
        except OSError as exc:
            raise SelectionError(f"Unable to start command: {exc}") from exc
        if result.stdout:
            log.write(result.stdout)
            if not result.stdout.endswith("\n"):
                log.write("\n")
        if result.stderr:
            log.write(result.stderr)
            if not result.stderr.endswith("\n"):
                log.write("\n")
        if result.returncode != 0:
            raise SelectionError(
                "Command failed with exit code "
                f"{result.returncode}: {' '.join(str(part) for part in command)}"
            )


def validate_file(path: Path, label: str) -> None:
    if not path.is_file() or path.stat().st_size == 0:
        raise SelectionError(f"{label} is missing or empty: {path}")


def find_alignment_index(path: Path) -> Path:
    candidates: list[Path]
    suffix = path.suffix.lower()
    if suffix == ".cram":
        candidates = [Path(f"{path}.crai"), path.with_suffix(".crai")]
    elif suffix == ".bam":
        candidates = [Path(f"{path}.bai"), path.with_suffix(".bai")]
    else:
        raise SelectionError(f"Unsupported alignment extension: {path}")
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    raise SelectionError(f"No index found for {path}; checked {candidates}")


def infer_sample_id(path: Path) -> str:
    name = path.name
    for suffix in (
        ".final.cram",
        ".final.bam",
        ".cram",
        ".bam",
    ):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    return name.split(".")[0].split("_")[0]


def find_alignments(input_dir: Path) -> list[AlignmentInput]:
    if not input_dir.is_dir():
        raise SelectionError(f"Alignment directory does not exist: {input_dir}")
    paths = sorted(
        path
        for path in input_dir.iterdir()
        if path.is_file() and path.suffix.lower() in {".bam", ".cram"}
    )
    if not paths:
        raise SelectionError(f"No BAM/CRAM files found in {input_dir}")
    alignments = [AlignmentInput(infer_sample_id(path), path) for path in paths]
    duplicate_ids = {
        sample_id
        for sample_id in (record.sample_id for record in alignments)
        if sum(1 for record in alignments if record.sample_id == sample_id) > 1
    }
    if duplicate_ids:
        raise SelectionError(f"Duplicate sample IDs inferred from alignments: {duplicate_ids}")
    for record in alignments:
        validate_file(record.path, "alignment")
        validate_file(find_alignment_index(record.path), "alignment index")
    return alignments


def read_bed_contigs(bed_path: Path) -> list[str]:
    validate_file(bed_path, "regions BED")
    contigs: list[str] = []
    seen: set[str] = set()
    with bed_path.open(encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                raise SelectionError(f"Invalid BED row at {bed_path}:{line_number}")
            contig = fields[0]
            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError as exc:
                raise SelectionError(
                    f"Invalid BED coordinates at {bed_path}:{line_number}"
                ) from exc
            if start < 0 or end <= start:
                raise SelectionError(f"Invalid BED interval at {bed_path}:{line_number}")
            if contig not in seen:
                contigs.append(contig)
                seen.add(contig)
    if not contigs:
        raise SelectionError(f"BED contains no intervals: {bed_path}")
    return contigs


def write_contig_beds(regions_bed: Path, contigs: Iterable[str], output_dir: Path) -> dict[str, Path]:
    wanted = set(contigs)
    paths = {contig: output_dir / f"{contig}.bed" for contig in wanted}
    handles = {contig: paths[contig].open("w", encoding="utf-8") for contig in wanted}
    try:
        with regions_bed.open(encoding="utf-8") as source:
            for raw_line in source:
                if not raw_line.strip() or raw_line.startswith("#"):
                    continue
                contig = raw_line.split("\t", 1)[0]
                if contig in handles:
                    handles[contig].write(raw_line)
    finally:
        for handle in handles.values():
            handle.close()
    return paths


def _contig_token_matches(filename: str, contig: str) -> bool:
    escaped = re.escape(contig)
    return re.search(rf"(^|[^A-Za-z0-9]){escaped}($|[^A-Za-z0-9])", filename) is not None


def map_vcfs_by_contig(
    vcf_dir: Path,
    contigs: Sequence[str],
    *,
    vcf_glob: str,
) -> dict[str, Path]:
    if not vcf_dir.is_dir():
        raise SelectionError(f"VCF directory does not exist: {vcf_dir}")
    vcfs = sorted(
        path
        for path in vcf_dir.glob(vcf_glob)
        if path.is_file() and path.name.endswith(".vcf.gz")
    )
    if not vcfs:
        raise SelectionError(f"No .vcf.gz files matching {vcf_glob} found in {vcf_dir}")

    mapping: dict[str, Path] = {}
    for contig in contigs:
        matches = [path for path in vcfs if _contig_token_matches(path.name, contig)]
        if len(matches) != 1:
            raise SelectionError(
                f"Expected one VCF for contig {contig}, found {len(matches)}: {matches}"
            )
        index = Path(f"{matches[0]}.tbi")
        validate_file(matches[0], "VCF")
        validate_file(index, "VCF index")
        mapping[contig] = matches[0]
    return mapping


def read_vcf_samples(vcf_path: Path, *, bcftools: str, log_dir: Path) -> set[str]:
    command = [bcftools, "query", "-l", str(vcf_path)]
    log_dir.mkdir(parents=True, exist_ok=True)
    try:
        result = subprocess.run(command, check=True, capture_output=True, text=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise SelectionError(f"Unable to read VCF samples from {vcf_path}: {exc}") from exc
    with (log_dir / "commands.log").open("a", encoding="utf-8") as log:
        log.write("$ " + " ".join(command) + "\n")
    return {line.strip() for line in result.stdout.splitlines() if line.strip()}


def select_samples(
    alignments: Sequence[AlignmentInput],
    vcf_samples: set[str],
    *,
    count: int,
    seed: int,
    include_samples: set[str] | None = None,
) -> list[AlignmentInput]:
    if count < 1:
        raise SelectionError("--sample-count must be at least 1")
    eligible = [record for record in alignments if record.sample_id in vcf_samples]
    if include_samples is not None:
        missing = sorted(include_samples - {record.sample_id for record in eligible})
        if missing:
            raise SelectionError(f"Requested samples are not available in BAM/CRAM and VCF: {missing}")
        eligible = [record for record in eligible if record.sample_id in include_samples]
    if len(eligible) < count:
        raise SelectionError(
            f"Only {len(eligible)} eligible samples available, cannot select {count}"
        )
    rng = random.Random(seed)
    return sorted(rng.sample(eligible, count), key=lambda record: record.sample_id)


def parse_read_group_samples(header: str) -> set[str]:
    samples: set[str] = set()
    for line in header.splitlines():
        if not line.startswith("@RG\t"):
            continue
        tags = dict(
            field.split(":", 1)
            for field in line.split("\t")[1:]
            if ":" in field
        )
        sample = tags.get("SM", "").strip()
        if sample:
            samples.add(sample)
    return samples


def check_alignment_sample_and_read_tags(
    record: AlignmentInput,
    *,
    regions_bed: Path,
    reference_fasta: Path,
    samtools: str,
    read_limit: int,
    log_dir: Path,
) -> dict[str, object]:
    header_cmd = [samtools, "view", "-H", str(record.path)]
    try:
        header_result = subprocess.run(
            header_cmd,
            check=True,
            capture_output=True,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError) as exc:
        raise SelectionError(f"Unable to read alignment header for {record.path}: {exc}") from exc
    with (log_dir / "commands.log").open("a", encoding="utf-8") as log:
        log.write("$ " + " ".join(header_cmd) + "\n")
    header_samples = parse_read_group_samples(header_result.stdout)
    if header_samples != {record.sample_id}:
        raise SelectionError(
            f"{record.path} header @RG SM values are {sorted(header_samples)}, "
            f"expected {record.sample_id}"
        )

    view_cmd = [
        samtools,
        "view",
        "-T",
        str(reference_fasta),
        "-L",
        str(regions_bed),
        str(record.path),
    ]
    with (log_dir / "commands.log").open("a", encoding="utf-8") as log:
        log.write("$ " + " ".join(view_cmd) + f"  # first {read_limit} reads inspected\n")
    try:
        proc = subprocess.Popen(
            view_cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as exc:
        raise SelectionError(f"Unable to inspect reads for {record.path}: {exc}") from exc

    inspected = 0
    missing_rg = 0
    assert proc.stdout is not None
    for line in proc.stdout:
        if inspected >= read_limit:
            proc.terminate()
            break
        inspected += 1
        fields = line.rstrip("\n").split("\t")
        if not any(field.startswith("RG:Z:") for field in fields[11:]):
            missing_rg += 1
    _, stderr = proc.communicate()
    if proc.returncode not in (0, -15, 143):
        raise SelectionError(f"samtools read inspection failed for {record.path}: {stderr}")
    if missing_rg:
        raise SelectionError(
            f"{record.path} has {missing_rg}/{inspected} inspected reads without RG tag"
        )
    return {
        "sample_id": record.sample_id,
        "header_sm": sorted(header_samples),
        "inspected_reads": inspected,
        "reads_missing_rg": missing_rg,
    }


def extract_bam(
    record: AlignmentInput,
    *,
    regions_bed: Path,
    reference_fasta: Path,
    output_bam: Path,
    threads: int,
    samtools: str,
    log_dir: Path,
    force: bool,
) -> None:
    output_index = Path(f"{output_bam}.bai")
    if (output_bam.exists() or output_index.exists()) and not force:
        raise SelectionError(f"Output exists, use --force to replace: {output_bam}")
    output_bam.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{record.sample_id}.bam-", dir=output_bam.parent) as tmp:
        tmp_dir = Path(tmp)
        unsorted_bam = tmp_dir / "selected.unsorted.bam"
        sorted_bam = tmp_dir / output_bam.name
        sorted_index = Path(f"{sorted_bam}.bai")
        run_command(
            [
                samtools,
                "view",
                "-@",
                str(threads),
                "-T",
                str(reference_fasta),
                "-h",
                "-b",
                "-M",
                "-L",
                str(regions_bed),
                "-o",
                str(unsorted_bam),
                str(record.path),
            ],
            log_dir=log_dir,
        )
        run_command(
            [
                samtools,
                "sort",
                "-@",
                str(threads),
                "-O",
                "BAM",
                "-o",
                str(sorted_bam),
                str(unsorted_bam),
            ],
            log_dir=log_dir,
        )
        run_command([samtools, "quickcheck", "-v", str(sorted_bam)], log_dir=log_dir)
        run_command(
            [samtools, "index", "-@", str(threads), "-o", str(sorted_index), str(sorted_bam)],
            log_dir=log_dir,
        )
        os.replace(sorted_bam, output_bam)
        os.replace(sorted_index, output_index)


def build_sample_vcf(
    sample_id: str,
    *,
    contigs: Sequence[str],
    contig_beds: dict[str, Path],
    vcfs_by_contig: dict[str, Path],
    output_vcf: Path,
    bcftools: str,
    log_dir: Path,
    force: bool,
) -> None:
    output_index = Path(f"{output_vcf}.tbi")
    if (output_vcf.exists() or output_index.exists()) and not force:
        raise SelectionError(f"Output exists, use --force to replace: {output_vcf}")
    output_vcf.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{sample_id}.vcf-", dir=output_vcf.parent) as tmp:
        tmp_dir = Path(tmp)
        parts: list[Path] = []
        for contig in contigs:
            part = tmp_dir / f"{sample_id}.{contig}.bcf"
            run_command(
                [
                    bcftools,
                    "view",
                    "--regions-overlap",
                    "1",
                    "-R",
                    str(contig_beds[contig]),
                    "-s",
                    sample_id,
                    "-Ob",
                    "-o",
                    str(part),
                    str(vcfs_by_contig[contig]),
                ],
                log_dir=log_dir,
            )
            run_command([bcftools, "index", "-f", str(part)], log_dir=log_dir)
            parts.append(part)

        merged_bcf = tmp_dir / f"{sample_id}.merged.bcf"
        if len(parts) == 1:
            shutil.copyfile(parts[0], merged_bcf)
        else:
            run_command(
                [bcftools, "concat", "-a", "-Ou", "-o", str(merged_bcf), *map(str, parts)],
                log_dir=log_dir,
            )

        sorted_vcf = tmp_dir / output_vcf.name
        run_command(
            [bcftools, "sort", "-Oz", "-o", str(sorted_vcf), str(merged_bcf)],
            log_dir=log_dir,
        )
        run_command([bcftools, "index", "-f", "-t", str(sorted_vcf)], log_dir=log_dir)
        os.replace(sorted_vcf, output_vcf)
        os.replace(Path(f"{sorted_vcf}.tbi"), output_index)


def write_manifest(
    *,
    output_dir: Path,
    selected: Sequence[AlignmentInput],
    regions_bed: Path,
    reference_fasta: Path,
    bam_dir: Path,
    vcf_dir: Path,
    seed: int,
    read_checks: Sequence[dict[str, object]],
) -> None:
    metadata_dir = output_dir / "metadata"
    metadata_dir.mkdir(parents=True, exist_ok=True)
    (metadata_dir / "selected_samples.txt").write_text(
        "\n".join(record.sample_id for record in selected) + "\n",
        encoding="utf-8",
    )
    with (metadata_dir / "outputs.tsv").open("w", encoding="utf-8") as handle:
        handle.write("sample_id\tinput_alignment\tbam\tbam_index\tvcf\tvcf_index\n")
        for record in selected:
            bam = bam_dir / f"{record.sample_id}.regions.bam"
            vcf = vcf_dir / f"{record.sample_id}.regions.vcf.gz"
            handle.write(
                f"{record.sample_id}\t{record.path}\t{bam}\t{bam}.bai\t{vcf}\t{vcf}.tbi\n"
            )
    manifest = {
        "sample_count": len(selected),
        "seed": seed,
        "regions_bed": str(regions_bed),
        "reference_fasta": str(reference_fasta),
        "samples": [record.sample_id for record in selected],
        "read_group_checks": list(read_checks),
    }
    (metadata_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Select random 1000 Genomes samples and create sorted/indexed regional "
            "BAM and matching per-sample VCF files."
        )
    )
    parser.add_argument("--sample-count", type=int, required=True)
    parser.add_argument("--regions-bed", type=Path, required=True)
    parser.add_argument("--alignment-dir", type=Path, required=True)
    parser.add_argument("--vcf-dir", type=Path, required=True)
    parser.add_argument("--vcf-glob", default="*.recalibrated_variants.vcf.gz")
    parser.add_argument("--reference-fasta", type=Path, default=DEFAULT_REFERENCE)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument(
        "--sample",
        action="append",
        help="Restrict eligible samples before random selection; may be repeated",
    )
    parser.add_argument(
        "--read-tag-check-count",
        type=int,
        default=100,
        help="Number of regional reads per selected sample to inspect for RG tags",
    )
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    try:
        if args.threads < 1:
            raise SelectionError("--threads must be at least 1")
        if args.read_tag_check_count < 0:
            raise SelectionError("--read-tag-check-count must be >= 0")
        validate_file(args.reference_fasta, "reference FASTA")
        validate_file(Path(f"{args.reference_fasta}.fai"), "reference FASTA index")
        contigs = read_bed_contigs(args.regions_bed)
        output_dir = args.output_dir
        bam_dir = output_dir / "bams"
        vcf_dir = output_dir / "vcfs"
        log_dir = output_dir / "metadata"
        log_dir.mkdir(parents=True, exist_ok=True)

        alignments = find_alignments(args.alignment_dir)
        vcfs_by_contig = map_vcfs_by_contig(
            args.vcf_dir,
            contigs,
            vcf_glob=args.vcf_glob,
        )
        vcf_samples = read_vcf_samples(
            next(iter(vcfs_by_contig.values())),
            bcftools=args.bcftools,
            log_dir=log_dir,
        )
        selected = select_samples(
            alignments,
            vcf_samples,
            count=args.sample_count,
            seed=args.seed,
            include_samples=set(args.sample) if args.sample else None,
        )

        read_checks: list[dict[str, object]] = []
        if args.read_tag_check_count:
            for record in selected:
                read_checks.append(
                    check_alignment_sample_and_read_tags(
                        record,
                        regions_bed=args.regions_bed,
                        reference_fasta=args.reference_fasta,
                        samtools=args.samtools,
                        read_limit=args.read_tag_check_count,
                        log_dir=log_dir,
                    )
                )

        with tempfile.TemporaryDirectory(prefix=".contig-beds-", dir=output_dir) as tmp:
            contig_beds = write_contig_beds(args.regions_bed, contigs, Path(tmp))
            for record in selected:
                extract_bam(
                    record,
                    regions_bed=args.regions_bed,
                    reference_fasta=args.reference_fasta,
                    output_bam=bam_dir / f"{record.sample_id}.regions.bam",
                    threads=args.threads,
                    samtools=args.samtools,
                    log_dir=log_dir,
                    force=args.force,
                )
                build_sample_vcf(
                    record.sample_id,
                    contigs=contigs,
                    contig_beds=contig_beds,
                    vcfs_by_contig=vcfs_by_contig,
                    output_vcf=vcf_dir / f"{record.sample_id}.regions.vcf.gz",
                    bcftools=args.bcftools,
                    log_dir=log_dir,
                    force=args.force,
                )

        write_manifest(
            output_dir=output_dir,
            selected=selected,
            regions_bed=args.regions_bed,
            reference_fasta=args.reference_fasta,
            bam_dir=bam_dir,
            vcf_dir=vcf_dir,
            seed=args.seed,
            read_checks=read_checks,
        )
    except SelectionError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    print(f"Selected {len(selected)} samples:")
    for record in selected:
        print(f"  {record.sample_id}")
    print(f"Wrote regional BAM/VCF files to {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
