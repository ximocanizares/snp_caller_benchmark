from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import ClassVar, Iterable

from snp_pipeline.errors import ComparisonError, NormalizationError, PipelineError


QUALITY_SCHEMA_VERSION = "giab-allele-quality-v2"


@dataclass(frozen=True)
class NormalizedVariant:
    chrom: str
    pos: int
    ref: str
    alt: str
    qual: float

    def __post_init__(self) -> None:
        if self.pos < 1:
            raise ComparisonError("Variant position must be at least one.")
        if not self.ref or not self.alt:
            raise ComparisonError("Variant REF and ALT alleles cannot be empty.")
        if not isfinite(self.qual) or self.qual < 0:
            raise ComparisonError("Variant QUAL must be finite and non-negative.")

    @property
    def key(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alt)

    @property
    def variant_type(self) -> str:
        return "SNP" if len(self.ref) == 1 and len(self.alt) == 1 else "INDEL"


@dataclass(frozen=True)
class QualityRecord:
    run_id: str
    caller: str
    sample_id: str
    coverage: float
    variant_type: str
    status: str
    qual: float
    truth_total: int
    chrom: str
    pos: int
    ref: str
    alt: str
    schema_version: str = QUALITY_SCHEMA_VERSION

    FIELDNAMES: ClassVar[tuple[str, ...]] = (
        "schema_version",
        "run_id",
        "caller",
        "sample_id",
        "coverage",
        "variant_type",
        "status",
        "qual",
        "truth_total",
        "chrom",
        "pos",
        "ref",
        "alt",
    )

    def __post_init__(self) -> None:
        if self.schema_version != QUALITY_SCHEMA_VERSION:
            raise ComparisonError(f"Unsupported quality schema: {self.schema_version}")
        if self.variant_type not in {"SNP", "INDEL"}:
            raise ComparisonError(f"Unsupported variant type: {self.variant_type}")
        if not isfinite(self.coverage) or self.coverage <= 0:
            raise ComparisonError("Coverage must be finite and greater than zero.")
        if self.status not in {"TP", "FP"}:
            raise ComparisonError(f"Unsupported quality status: {self.status}")
        if not isfinite(self.qual) or self.qual < 0:
            raise ComparisonError("QUAL must be finite and non-negative.")
        if self.truth_total < 0:
            raise ComparisonError("truth_total cannot be negative.")

    def as_row(self) -> dict[str, object]:
        return {
            field: getattr(self, field)
            for field in self.FIELDNAMES
        }

    @classmethod
    def from_row(cls, row: dict[str, str]) -> QualityRecord:
        return cls(
            schema_version=row["schema_version"],
            run_id=row["run_id"],
            caller=row["caller"],
            sample_id=row["sample_id"],
            coverage=float(row["coverage"]),
            variant_type=row["variant_type"],
            status=row["status"],
            qual=float(row["qual"]),
            truth_total=int(row["truth_total"]),
            chrom=row["chrom"],
            pos=int(row["pos"]),
            ref=row["ref"],
            alt=row["alt"],
        )


@dataclass(frozen=True)
class GenotypeQualityRecord:
    run_id: str
    caller: str
    sample_id: str
    coverage: float
    variant_type: str
    status: str
    zygosity: str
    gq: int
    gq_source: str
    depth: int | None
    truth_total: int
    chrom: str
    pos: int
    ref: str
    alt: str

    def __post_init__(self) -> None:
        if self.variant_type not in {"SNP", "INDEL"}:
            raise ComparisonError(f"Unsupported variant type: {self.variant_type}")
        if self.status not in {"concordant", "discordant", "caller_only"}:
            raise ComparisonError(f"Unsupported genotype quality status: {self.status}")
        if self.zygosity not in {"heterozygous", "homozygous", "unknown"}:
            raise ComparisonError(f"Unsupported genotype zygosity: {self.zygosity}")
        if self.gq < 0:
            raise ComparisonError("GQ must be non-negative.")
        if self.gq_source not in {"native", "estimated_from_GL", "estimated_from_PL"}:
            raise ComparisonError(f"Unsupported GQ source: {self.gq_source}")
        if self.depth is not None and self.depth < 0:
            raise ComparisonError("DP/depth must be non-negative.")
        if self.truth_total < 0:
            raise ComparisonError("truth_total cannot be negative.")


# One bin per integer GQ, and one for anything above. The domain is the
# field's own: VCF GQ is Phred-scaled and conventionally capped at 99, which
# the GL and PL estimators in `benchmark.mendelian` also enforce, so 0..99
# resolves every value the study has ever observed -- 217,442 genotypes over
# seven coverages and four callers, 100 distinct values, none at or above 100.
# The overflow bin is kept anyway because `parse_gq` does not cap a *native*
# GQ, and a caller that emits 255 must land somewhere rather than be dropped.
GQ_HISTOGRAM_CAP = 99
# DP has no such ceiling, so the cap is a choice and it is measured, on the
# study's own 300x arm and against the figure the numbers are drawn into.
#
# The depth view scales each panel by the 99th percentile of its own DP, so a
# cap below that percentile puts the number the axis is built from inside the
# overflow. Two details of that statistic decide the cap, and both are
# properties of the view rather than of the data. It is a rank percentile, not
# an interpolated one -- `_depths[min(len(_depths) - 1, int(0.99 *
# len(_depths)))]` in `marimo/trio_dashboard.py` -- so it is always an observed
# depth. And its panels pool the callers: the view loops over `variant_type`
# alone and takes `sample_id` and `coverage` from its selectors, so the 300x
# arm is six panels, three samples by two variant types, and not the
# twenty-four a per-caller decomposition would suggest.
#
# Those six, by rank p99: HG002 418 for INDELs and 401 for SNPs, HG003 395 and
# 400, HG004 472 and 446. A cap of 400 leaves four of the six with their axis
# statistic inside the overflow, 450 leaves one, and 500 leaves none, the
# widest being HG004's INDELs at 472.
#
# So 500: every panel's axis statistic resolved, with 5.9% to spare over the
# widest; 398 occupied integer bins and the overflow, where the coarse 50+ bin
# held 99.6% of the arm in a single bar and no bin now holds more than 0.685%;
# and an overflow that is occupied rather than decorative -- 3 genotypes, the
# deepest being 535. 550 or 600 would be exact on this data and would publish
# an overflow that never fills, which says less, not more. The published mean
# does not decide this and could not: holding everything above the cap at the
# cap displaces the 300x mean DP by 0.61 at a cap of 400 and by 0.0064 at 500,
# which is nothing at either. A deeper run would put HG004's INDEL panel back
# in the overflow; what it would not do is lose the genotypes, which is the
# point of the overflow.
DP_HISTOGRAM_CAP = 500


def integer_histogram_bin(
    value: int,
    *,
    cap: int,
    error: type[PipelineError] = ComparisonError,
) -> tuple[int, str]:
    """Bin an integer per value up to ``cap``, everything above into one bin.

    Returns the bin's lower bound and its label, ``"37"`` below the cap and
    ``"501+"`` above it. The overflow keeps the table bounded -- at most
    ``cap + 2`` bins however large the callset -- without losing the values it
    covers, which a truncated axis would.

    Only integers are binned. The two values are published as ``bin_start``
    and ``bin``, an integer and its decimal string, so a float would write
    ``3.7`` into a column documented as integers and a ``"3.7"`` label that no
    coarser view could group with anything. ``parse_gq`` and ``parse_depth``
    both return integers, so nothing reaches this with a float today; it is
    refused here rather than trusted to stay that way. A ``bool`` is refused
    for the same reason, being an ``int`` whose label would read ``"True"``.
    """
    if cap < 0:
        raise error(f"A histogram cap must be non-negative, got {cap}")
    if not isinstance(value, int) or isinstance(value, bool):
        raise error(f"A histogram value must be an integer, got {value!r}")
    if value < 0:
        raise error(f"A histogram value must be non-negative, got {value}")
    if value > cap:
        return cap + 1, f"{cap + 1}+"
    return value, str(value)


DEFAULT_QUAL_SWEEP_POINTS = 200


def qual_sweep_thresholds(
    quals: Iterable[float],
    *,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
    error: type[PipelineError] = ComparisonError,
) -> tuple[float, ...]:
    """A bounded grid of QUAL thresholds drawn from the observed distribution.

    Sweeping every distinct observed QUAL makes the sweep grow with the
    callset: a float QUAL gives almost every variant its own value, so
    summarizing a million variants would take a million rows.

    The grid is taken at evenly spaced ranks of the **variants**, not of the
    set of distinct values. That distinction is the whole point. Ranking
    distinct values spends the budget where the values are rather than where
    the variants are, so a caller whose QUAL ties heavily -- DeepVariant
    rounds to one decimal -- gets its sparse tail finely sampled while the
    mode is stepped over entirely, leaving a large share of the callset
    inside a single gap. Ranking variants puts a threshold wherever enough of
    them accumulate.

    Both ends are kept exact, because that is where a reader looks first, and
    ties collapse, so a distribution concentrated on few values yields fewer
    than ``points`` thresholds rather than repeating one.

    ``error`` names the failure the caller's stage reports, so the same rule
    can be enforced from the Mendelian comparison and from reporting without
    either one borrowing the other's error class: a ``PipelineError`` carries
    ``code``, ``stage`` and ``exit_code`` into structured output, and a
    reporting failure that announced itself as a comparison failure would
    misreport all three. This is the convention in this codebase for a shared
    rule that crosses stage boundaries -- one guard, the stage injected --
    rather than repeating the guard at each call site and letting the rule
    drift.
    """
    if points < 2:
        raise error(
            f"A QUAL sweep needs at least two grid points, got {points}",
        )
    ordered = sorted(float(qual) for qual in quals)
    if not ordered:
        return ()
    last_index = len(ordered) - 1
    selected = {
        ordered[round(index * last_index / (points - 1))] for index in range(points)
    }
    selected.update((ordered[0], ordered[-1]))
    return tuple(sorted(selected))


def anchored_qual_sweep_grid(
    quals: Iterable[float],
    *,
    points: int = DEFAULT_QUAL_SWEEP_POINTS,
    error: type[PipelineError] = ComparisonError,
) -> tuple[float, ...]:
    """The ranked thresholds with the unfiltered baseline in front of them.

    Zero is prepended rather than assumed. The lowest observed QUAL is not the
    same row as no threshold at all -- a record with ``QUAL=.`` passes only the
    zero threshold -- and a reader comparing a sweep against anything needs the
    unfiltered point to compare it to. Ties collapse, so a callset whose
    minimum is already zero yields one row for it rather than two.

    It lives beside ``qual_sweep_thresholds`` because both sweeps in this
    codebase want the same grid, and the two lines that make it had been
    written out twice, in modules that share nothing else.
    """
    return tuple(
        sorted(
            dict.fromkeys((0.0, *qual_sweep_thresholds(quals, points=points, error=error)))
        )
    )


def parse_normalized_vcf(text: str) -> list[NormalizedVariant]:
    variants: list[NormalizedVariant] = []
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 8:
            raise NormalizationError(
                "Normalized VCF row has fewer than eight columns.",
                code="NORMALIZED_VCF_ROW_INVALID",
                context={"row": line},
            )
        chrom, pos, _identifier, ref, alt, qual = fields[:6]
        if alt.startswith("<") or alt == "*" or qual == ".":
            continue
        variants.append(
            NormalizedVariant(
                chrom=chrom,
                pos=int(pos),
                ref=ref,
                alt=alt,
                qual=float(qual),
            )
        )
    return variants


def _run_normalization_command(command: list[str], **kwargs: object) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(command, check=True, **kwargs)
    except OSError as exc:
        raise NormalizationError(
            f"Unable to start normalization command: {exc}",
            code="NORMALIZATION_TOOL_UNAVAILABLE",
            context={"command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        raise NormalizationError(
            f"Normalization command failed with exit code {exc.returncode}.",
            code="NORMALIZATION_COMMAND_FAILED",
            context={"command": command, "return_code": exc.returncode},
        ) from exc


def normalize_vcf(
    vcf_path: Path,
    *,
    reference_fasta: Path,
    regions_bed: Path,
    bcftools: str = "bcftools",
) -> list[NormalizedVariant]:
    with tempfile.TemporaryDirectory(prefix="snp-pipeline-quality-") as temp_dir:
        normalized_bcf = Path(temp_dir) / "normalized.bcf"
        write_normalized_bcf(
            vcf_path,
            normalized_bcf,
            reference_fasta=reference_fasta,
            regions_bed=regions_bed,
            bcftools=bcftools,
            index=False,
        )
        return load_normalized_bcf(normalized_bcf, bcftools=bcftools)


def normalized_bcf_index_path(bcf_path: Path) -> Path:
    return Path(f"{bcf_path}.csi")


def write_normalized_bcf(
    vcf_path: Path,
    output_bcf: Path,
    *,
    reference_fasta: Path,
    regions_bed: Path,
    bcftools: str = "bcftools",
    index: bool = True,
) -> None:
    output_bcf.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="snp-pipeline-normalized-bcf-") as temp_dir:
        temp_dir_path = Path(temp_dir)
        filtered_bcf = temp_dir_path / "filtered.bcf"
        temp_bcf = temp_dir_path / "normalized.bcf"
        _run_normalization_command(
            [
                bcftools,
                "view",
                "-R",
                str(regions_bed),
                "-f",
                "PASS,.",
                "-Ou",
                "-o",
                str(filtered_bcf),
                str(vcf_path),
            ],
        )
        _run_normalization_command(
            [
                bcftools,
                "norm",
                "-f",
                str(reference_fasta),
                "-m",
                "-any",
                "-Ob",
                "-o",
                str(temp_bcf),
                str(filtered_bcf),
            ],
        )
        shutil.move(str(temp_bcf), output_bcf)
    if index:
        _run_normalization_command(
            [
                bcftools,
                "index",
                "--force",
                str(output_bcf),
            ],
        )


def load_normalized_bcf(
    bcf_path: Path,
    *,
    bcftools: str = "bcftools",
) -> list[NormalizedVariant]:
    result = _run_normalization_command(
        [
            bcftools,
            "view",
            "-i",
            'GT="alt"',
            "-Ov",
            str(bcf_path),
        ],
        capture_output=True,
        text=True,
    )
    return parse_normalized_vcf(result.stdout)


def classify_quality_records(
    *,
    truth_variants: Iterable[NormalizedVariant],
    query_variants: Iterable[NormalizedVariant],
    caller: str,
    run_id: str,
    sample_id: str,
    coverage: float,
) -> list[QualityRecord]:
    truth_variants = list(truth_variants)
    truth_keys = {variant.key for variant in truth_variants}
    truth_totals = {
        variant_type: sum(
            variant.variant_type == variant_type for variant in truth_variants
        )
        for variant_type in ("SNP", "INDEL")
    }
    return [
        QualityRecord(
            run_id=run_id,
            caller=caller,
            sample_id=sample_id,
            coverage=coverage,
            variant_type=variant.variant_type,
            status="TP" if variant.key in truth_keys else "FP",
            qual=variant.qual,
            truth_total=truth_totals[variant.variant_type],
            chrom=variant.chrom,
            pos=variant.pos,
            ref=variant.ref,
            alt=variant.alt,
        )
        for variant in query_variants
    ]


def write_quality_tsv(records: Iterable[QualityRecord], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    ordered_records = sorted(
        records,
        key=lambda record: (
            record.caller,
            record.variant_type,
            record.chrom,
            record.pos,
            record.ref,
            record.alt,
        ),
    )
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=QualityRecord.FIELDNAMES, delimiter="\t")
        writer.writeheader()
        writer.writerows(record.as_row() for record in ordered_records)


def load_quality_tsv(input_path: Path) -> list[QualityRecord]:
    with input_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != QualityRecord.FIELDNAMES:
            raise ComparisonError(f"Invalid quality table columns in {input_path}")
        return [QualityRecord.from_row(row) for row in reader]


def parse_query_argument(value: str) -> tuple[str, Path]:
    caller, separator, path = value.partition("=")
    if not separator or not caller or not path:
        raise argparse.ArgumentTypeError("query must use CALLER=PATH format")
    return caller, Path(path)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build exact normalized-allele TP/FP quality table"
    )
    parser.add_argument("--truth-vcf", required=True, type=Path)
    parser.add_argument("--query", action="append", required=True, type=parse_query_argument)
    parser.add_argument("--reference-fasta", required=True, type=Path)
    parser.add_argument("--regions-bed", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--coverage", required=True, type=float)
    parser.add_argument("--bcftools", default="bcftools")
    args = parser.parse_args()

    truth_variants = normalize_vcf(
        args.truth_vcf,
        reference_fasta=args.reference_fasta,
        regions_bed=args.regions_bed,
        bcftools=args.bcftools,
    )
    records = [
        record
        for caller, query_path in args.query
        for record in classify_quality_records(
            truth_variants=truth_variants,
            query_variants=normalize_vcf(
                query_path,
                reference_fasta=args.reference_fasta,
                regions_bed=args.regions_bed,
                bcftools=args.bcftools,
            ),
            caller=caller,
            run_id=args.run_id,
            sample_id=args.sample_id,
            coverage=args.coverage,
        )
    ]
    write_quality_tsv(records, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
