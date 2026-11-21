from __future__ import annotations

import argparse
import gzip
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from snp_pipeline.benchmark.stratifications import load_bed
from snp_pipeline.errors import CallerExecutionError, InputValidationError
from snp_pipeline.population import (
    configured_outputs_root,
    CanonicalVcfNormalizationResult,
    PopAnalysisBcfCacheResult,
    PopulationConfig,
    build_pop_derived_artifact_fingerprint,
    fingerprint_sidecar_path,
    load_population_config,
    require_bgzf_eof_block,
    reusable_fingerprint,
    validate_pop_multisample_vcf_output,
    write_canonical_normalized_vcf,
    write_dependency_fingerprint,
    write_fingerprinted_json_artifact,
    write_pop_analysis_bcf_cache,
)


POP_REFERENCE_SCHEMA_VERSION = "ibs-reference-callset-v1"


@dataclass(frozen=True)
class PopReferenceMergeResult:
    """What the reference merge did, described in the paths it leaves behind.

    ``command`` and ``index_command`` both name the callset's final path, on
    every return path and whether or not this run did the work. The run merges
    and indexes inside a temporary directory and moves the result into place,
    but that directory is the atomic write and not the provenance: its name is
    new every run, it is gone by the time anyone reads the manifest, and
    recording it would make two identical runs write different manifests. The
    final paths are what the fingerprint hashes, so these two fields say the
    same thing the reuse decision says.
    """

    output_vcf: Path
    output_index: Path
    runtime_seconds: float | None
    command: tuple[str, ...]
    index_command: tuple[str, ...]
    skipped: bool = False
    dry_run: bool = False

    def to_metadata(self, *, project_root: Path) -> dict[str, Any]:
        return {
            "tool": "bcftools",
            "command": list(self.command),
            "index_command": list(self.index_command),
            "output_vcf": _project_path(project_root, self.output_vcf),
            "output_vcf_index": _project_path(project_root, self.output_index),
            "runtime_seconds": self.runtime_seconds,
            "skipped": self.skipped,
            "dry_run": self.dry_run,
        }


@dataclass(frozen=True)
class PopReferenceCallsetResult:
    output_dir: Path
    raw_vcf: Path
    raw_index: Path
    normalized_vcf: Path
    normalized_index: Path
    analysis_bcf: Path
    analysis_bcf_index: Path
    manifest_path: Path
    merge: PopReferenceMergeResult
    normalization: CanonicalVcfNormalizationResult
    bcf_cache: PopAnalysisBcfCacheResult
    dry_run: bool


def build_pop_reference_callset(
    config: PopulationConfig,
    *,
    output_dir: Path | None = None,
    bcftools: str = "bcftools",
    dry_run: bool = False,
    force: bool = False,
    validate_inputs: bool = True,
) -> PopReferenceCallsetResult:
    """Build the canonical multisample 1000 Genomes reference callset."""
    truth_dir = output_dir or _configured_output_dir(config.raw)
    # Relative to the study root, as every path below it is resolved; never to
    # the working directory.
    _runtime_path(config.project_root, truth_dir).mkdir(parents=True, exist_ok=True)

    if validate_inputs:
        validate_reference_inputs(config)

    raw_vcf = truth_dir / "truth_reference_cohort.raw.vcf.gz"
    normalized_vcf = truth_dir / "truth_reference_cohort.normalized.vcf.gz"
    analysis_bcf = truth_dir / "truth_reference_cohort.normalized.bcf"

    merge = _write_reference_raw_vcf(
        config,
        output_vcf=raw_vcf,
        bcftools=bcftools,
        dry_run=dry_run,
        force=force,
    )
    if not dry_run:
        validate_pop_multisample_vcf_output(config, merge.output_vcf, bcftools=bcftools)

    normalization = write_canonical_normalized_vcf(
        config,
        raw_vcf=merge.output_vcf,
        output_vcf=normalized_vcf,
        bcftools=bcftools,
        dry_run=dry_run,
        force=force or not merge.skipped,
    )
    if not dry_run:
        validate_pop_multisample_vcf_output(config, normalization.output_vcf, bcftools=bcftools)

    bcf_cache = write_pop_analysis_bcf_cache(
        config,
        input_vcf=normalization.output_vcf,
        output_bcf=analysis_bcf,
        bcftools=bcftools,
        dry_run=dry_run,
        force=force or not normalization.skipped,
    )

    manifest_path = truth_dir / "reference_manifest.json"
    _write_reference_manifest(
        config=config,
        manifest_path=manifest_path,
        output_dir=truth_dir,
        merge=merge,
        normalization=normalization,
        bcf_cache=bcf_cache,
        dry_run=dry_run,
    )

    return PopReferenceCallsetResult(
        output_dir=truth_dir,
        raw_vcf=merge.output_vcf,
        raw_index=merge.output_index,
        normalized_vcf=normalization.output_vcf,
        normalized_index=normalization.output_index,
        analysis_bcf=bcf_cache.output_bcf,
        analysis_bcf_index=bcf_cache.output_index,
        manifest_path=manifest_path,
        merge=merge,
        normalization=normalization,
        bcf_cache=bcf_cache,
        dry_run=dry_run,
    )


def validate_reference_inputs(config: PopulationConfig) -> None:
    """Validate per-sample 1000 Genomes VCF inputs for reference merge."""
    bed_contigs = {interval.chrom for interval in load_bed(config.regions_bed)}
    if not bed_contigs:
        raise InputValidationError(
            "IBS reference BED contains no contigs.",
            code="IBS_REFERENCE_BED_EMPTY",
            context={"regions_bed": str(config.regions_bed)},
        )
    for sample in config.samples:
        _require_file(sample.truth_vcf, field="truth_vcf")
        _require_file(sample.truth_vcf_index, field="truth_vcf_index")
        observed_samples = _read_vcf_sample_columns(sample.truth_vcf)
        if observed_samples != [sample.sample_id]:
            raise InputValidationError(
                "Truth VCF sample column does not match the IBS sample table.",
                code="IBS_REFERENCE_TRUTH_VCF_SAMPLE_MISMATCH",
                context={
                    "sample_id": sample.sample_id,
                    "truth_vcf": str(sample.truth_vcf),
                    "observed_samples": observed_samples,
                },
            )
        contigs = _read_vcf_contig_ids(sample.truth_vcf)
        missing = sorted(bed_contigs - contigs)
        if missing:
            raise InputValidationError(
                "Truth VCF header is missing benchmark BED contigs.",
                code="IBS_REFERENCE_TRUTH_VCF_CONTIG_MISSING",
                context={
                    "sample_id": sample.sample_id,
                    "truth_vcf": str(sample.truth_vcf),
                    "missing_contigs": missing,
                },
            )


def _write_reference_raw_vcf(
    config: PopulationConfig,
    *,
    output_vcf: Path,
    bcftools: str,
    dry_run: bool,
    force: bool,
) -> PopReferenceMergeResult:
    output_index = Path(f"{output_vcf}.tbi")
    command = _merge_command(config, output_vcf=output_vcf, bcftools=bcftools)
    index_command = _index_command(config, output_vcf=output_vcf, bcftools=bcftools)
    fingerprint = build_pop_derived_artifact_fingerprint(
        artifact_type="ibs_reference_raw_vcf",
        command=(*command, "&&", *index_command),
        input_paths=_reference_input_paths(config),
        output_paths=(output_vcf, output_index),
        parameters={
            "schema_version": POP_REFERENCE_SCHEMA_VERSION,
            "merge_tool": "bcftools merge",
            "restricted_to_regions": True,
            "sample_order": [sample.sample_id for sample in config.samples],
        },
        project_root=config.project_root,
    )
    fingerprint_path = fingerprint_sidecar_path(output_vcf)
    if dry_run:
        _write_placeholder(_runtime_path(config.project_root, output_vcf))
        _write_placeholder(_runtime_path(config.project_root, output_index))
        write_dependency_fingerprint(fingerprint_path, fingerprint, project_root=config.project_root)
        return PopReferenceMergeResult(
            output_vcf=output_vcf,
            output_index=output_index,
            runtime_seconds=0.0,
            command=command,
            index_command=index_command,
            dry_run=True,
        )
    reusable = reusable_fingerprint(
        output_paths=(output_vcf, output_index),
        fingerprint_path=fingerprint_path,
        expected=fingerprint,
        project_root=config.project_root,
        force=force,
    )
    if reusable is not None:
        return PopReferenceMergeResult(
            output_vcf=output_vcf,
            output_index=output_index,
            # Not zero: the output still cost what it cost when it was produced.
            runtime_seconds=reusable.runtime_seconds,
            command=command,
            index_command=index_command,
            skipped=True,
        )

    # bcftools merge only warns about a truth VCF cut short; cut after its
    # header, it would merge as a sample with no variant.
    for sample in config.samples:
        require_bgzf_eof_block(
            _runtime_path(config.project_root, sample.truth_vcf),
            what=f"Truth VCF of {sample.sample_id}",
        )
    runtime_output = _runtime_path(config.project_root, output_vcf)
    runtime_index = Path(f"{runtime_output}.tbi")
    runtime_output.parent.mkdir(parents=True, exist_ok=True)
    runtime_output.unlink(missing_ok=True)
    runtime_index.unlink(missing_ok=True)
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix=".ibs-reference-merge-", dir=runtime_output.parent) as tmp:
        tmp_dir = Path(tmp)
        temp_vcf = tmp_dir / output_vcf.name
        temp_index = Path(f"{temp_vcf}.tbi")
        merge_cmd = list(_merge_command(config, output_vcf=temp_vcf, bcftools=bcftools))
        executed_index_cmd = list(_index_command(config, output_vcf=temp_vcf, bcftools=bcftools))
        _run_checked(merge_cmd, code="IBS_REFERENCE_MERGE_FAILED")
        _run_checked(executed_index_cmd, code="IBS_REFERENCE_INDEX_FAILED")
        temp_vcf.replace(runtime_output)
        temp_index.replace(runtime_index)
    runtime_seconds = round(time.monotonic() - started, 3)
    write_dependency_fingerprint(
        fingerprint_path,
        fingerprint,
        project_root=config.project_root,
        runtime_seconds=runtime_seconds,
    )
    return PopReferenceMergeResult(
        output_vcf=output_vcf,
        output_index=output_index,
        runtime_seconds=runtime_seconds,
        command=command,
        index_command=index_command,
    )


def _merge_command(
    config: PopulationConfig,
    *,
    output_vcf: Path,
    bcftools: str,
) -> tuple[str, ...]:
    return (
        bcftools,
        "merge",
        "-R",
        str(config.regions_bed),
        "-Oz",
        "-o",
        str(_runtime_path(config.project_root, output_vcf)),
        *[str(sample.truth_vcf) for sample in config.samples],
    )


def _index_command(
    config: PopulationConfig,
    *,
    output_vcf: Path,
    bcftools: str,
) -> tuple[str, ...]:
    """The index pass of the reference merge, written once and bound to a path late.

    The same shape as _merge_command, and for the same reason: the fingerprint
    hashes this command against the callset's final path, while the run hands
    it the temporary file it is about to move into place. Spelling the flags
    twice is how a fingerprint comes to describe an index the pipeline never
    built -- swapping --tbi for --csi in the plan alone moves the recorded
    digest and runs exactly as before.
    """
    return (
        bcftools,
        "index",
        "--force",
        "--tbi",
        str(_runtime_path(config.project_root, output_vcf)),
    )


def _write_reference_manifest(
    *,
    config: PopulationConfig,
    manifest_path: Path,
    output_dir: Path,
    merge: PopReferenceMergeResult,
    normalization: CanonicalVcfNormalizationResult,
    bcf_cache: PopAnalysisBcfCacheResult,
    dry_run: bool,
) -> None:
    payload = {
        "schema_version": POP_REFERENCE_SCHEMA_VERSION,
        "created_time_utc": _utc_now_iso(),
        "benchmark_id": config.benchmark_id,
        "artifact": "ibs_reference_callset",
        "dry_run": dry_run,
        "sample_count": len(config.samples),
        "samples": [sample.sample_id for sample in config.samples],
        "scope": {
            "autosomal_only": True,
            "sex_chromosomes_excluded": True,
            "regions_bed": _project_path(config.project_root, config.regions_bed),
        },
        "reference": {
            "fasta": _project_path(config.project_root, config.reference_fasta),
            "fai": _project_path(config.project_root, config.reference_fai),
        },
        "inputs": {
            "sample_table": _project_path(config.project_root, config.sample_table),
            "truth_vcfs": [
                _project_path(config.project_root, sample.truth_vcf)
                for sample in config.samples
            ],
        },
        "merge": merge.to_metadata(project_root=config.project_root),
        "normalization": normalization.to_metadata(project_root=config.project_root),
        "analysis_bcf_cache": bcf_cache.to_metadata(project_root=config.project_root),
        "outputs": {
            "raw_vcf": _project_path(config.project_root, merge.output_vcf),
            "raw_vcf_index": _project_path(config.project_root, merge.output_index),
            "normalized_vcf": _project_path(config.project_root, normalization.output_vcf),
            "normalized_vcf_index": _project_path(config.project_root, normalization.output_index),
            "analysis_bcf": _project_path(config.project_root, bcf_cache.output_bcf),
            "analysis_bcf_index": _project_path(config.project_root, bcf_cache.output_index),
        },
    }
    write_fingerprinted_json_artifact(
        manifest_path,
        payload,
        artifact_type="ibs_reference_manifest",
        input_paths=(
            *_reference_input_paths(config),
            merge.output_vcf,
            merge.output_index,
            normalization.output_vcf,
            normalization.output_index,
            bcf_cache.output_bcf,
            bcf_cache.output_index,
        ),
        output_paths=(merge.output_vcf, normalization.output_vcf, bcf_cache.output_bcf),
        command=("build-ibs-reference-callset",),
        parameters={"output_dir": _project_path(config.project_root, output_dir)},
        project_root=config.project_root,
    )


def _reference_input_paths(config: PopulationConfig) -> tuple[Path, ...]:
    return (
        config.config_path,
        config.sample_table,
        config.reference_fasta,
        config.reference_fai,
        config.regions_bed,
        *(sample.truth_vcf for sample in config.samples),
        *(sample.truth_vcf_index for sample in config.samples),
    )


def _read_vcf_sample_columns(path: Path) -> list[str]:
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                return line.rstrip("\r\n").split("\t")[9:]
    raise InputValidationError(
        "Truth VCF contains no #CHROM header.",
        code="IBS_REFERENCE_TRUTH_VCF_HEADER_MISSING",
        context={"truth_vcf": str(path)},
    )


def _read_vcf_contig_ids(path: Path) -> set[str]:
    contigs: set[str] = set()
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                break
            if not line.startswith("##contig=<"):
                continue
            body = line.split("<", maxsplit=1)[1].split(">", maxsplit=1)[0]
            for item in body.split(","):
                if item.startswith("ID="):
                    contigs.add(item.removeprefix("ID=").strip('"'))
                    break
    if not contigs:
        raise InputValidationError(
            "Truth VCF header contains no contig declarations.",
            code="IBS_REFERENCE_TRUTH_VCF_CONTIGS_MISSING",
            context={"truth_vcf": str(path)},
        )
    return contigs


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def _require_file(path: Path, *, field: str) -> None:
    if not path.is_file():
        raise InputValidationError(
            f"Required IBS reference input file not found: {path}",
            code="IBS_REFERENCE_INPUT_MISSING",
            context={"field": field, "path": str(path)},
        )
    if path.stat().st_size == 0:
        raise InputValidationError(
            f"Required IBS reference input file is empty: {path}",
            code="IBS_REFERENCE_INPUT_EMPTY",
            context={"field": field, "path": str(path)},
        )


def _configured_output_dir(raw: dict[str, Any]) -> Path:
    return configured_outputs_root(raw) / "truth"


def _runtime_path(project_root: Path, path: Path) -> Path:
    if path.is_absolute():
        return path
    return project_root / path


def _project_path(project_root: Path, path: Path) -> str:
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _write_placeholder(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("dry-run placeholder\n", encoding="utf-8")


def _run_checked(command: list[str], *, code: str) -> None:
    try:
        subprocess.run(command, check=True, capture_output=True, text=True)
    except OSError as exc:
        raise CallerExecutionError(
            f"Unable to start IBS reference command: {exc}",
            code="IBS_REFERENCE_COMMAND_UNAVAILABLE",
            context={"command": command},
        ) from exc
    except subprocess.CalledProcessError as exc:
        detail = (exc.stderr or exc.stdout or str(exc)).strip()
        raise CallerExecutionError(
            f"IBS reference command failed: {detail}",
            code=code,
            context={"command": command, "return_code": exc.returncode, "detail": detail},
        ) from exc


def _utc_now_iso() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build the canonical IBS 1000 Genomes reference callset."
    )
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--skip-input-validation", action="store_true")
    args = parser.parse_args(argv)

    config = load_population_config(args.config)
    result = build_pop_reference_callset(
        config,
        output_dir=args.output_dir,
        bcftools=args.bcftools,
        dry_run=args.dry_run,
        force=args.force,
        validate_inputs=not args.skip_input_validation,
    )
    print(f"IBS reference callset -> {result.normalized_vcf}")
    print(f"IBS reference BCF cache -> {result.analysis_bcf}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
