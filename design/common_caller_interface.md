# Common Caller I/O Interface (v4)

This document defines a single input/output contract to run any variant caller
(FreeBayes, GATK, DeepVariant, pop_var_caller) through one orchestration layer.

## Goals

- Keep caller-specific details in adapters, not in pipeline stages.
- Make runs reproducible and comparable across callers.
- Ensure outputs are machine-readable and easy to audit.

## Entry point contract

Recommended command shape:

```bash
./scripts/run_caller.sh \
  --caller <freebayes|gatk|deepvariant|join_per_sample> \
  --manifest <path/to/manifest.yaml> \
  --output-dir <results/run_id/caller/sample_id> \
  [--caller-arg key=value ...]
```

The orchestrator is responsible for:

- validating inputs before execution,
- mapping canonical fields to caller-specific flags,
- writing normalized output artifacts,
- preserving command and environment provenance.

## Input manifest schema (canonical)

```yaml
run:
  run_id: "20260603_giab_na12878"
  sample_id: "NA12878"
  caller: "freebayes"

inputs:
  reference_build: "GRCh38"
  reference_fasta: "source/reference/GRCh38.fa"
  reference_fasta_fai: "source/reference/GRCh38.fa.fai"
  reads_bam: "source/bam/NA12878.bam"
  reads_bam_bai: "source/bam/NA12878.bam.bai"
  intervals_bed: null
  truth_vcf: null
  truth_vcf_tbi: null
  confident_bed: null

resources:
  threads: 8
  memory_gb: 32

runtime:
  telemetry_sampling_interval_seconds: 60
  calculate_output_checksums: false
  existing_output_policy: reuse

params:
  model_type: null
  emit_gvcf: false
  min_base_quality: null
  min_mapping_quality: null

caller_args:
  # Caller-specific passthrough options.
  # Must be explicit key/value pairs for traceability.
  - "--min-alternate-count=2"
```

Rules:

- Paths are repository-relative.
- Input files must exist and be readable.
- Index sidecar files are required when applicable.
- Null fields are allowed only when not required by selected caller.
- FASTA indexes and optional BED files receive a full structural validation.
- BAM and CRAM inputs must pass `samtools quickcheck`, and their declared
  indexes must be readable by `samtools idxstats`. This checks the index
  without scanning the complete alignment. Failures use the stable contract
  errors `ALIGNMENT_INVALID` and `ALIGNMENT_INDEX_INVALID` rather than relying
  on caller-specific diagnostics.
- BAM and CRAM headers must contain at least one `@RG` record. Every read group
  must define `ID` and `SM`, all `SM` values must identify one sample, and that
  sample must match `run.sample_id`. The validated `ID`, `SM`, `PL`, `LB`, and
  `PU` tags are recorded with alignment input provenance. Only the header is
  read; the complete alignment is not scanned.
- The FASTA index is the authoritative contig dictionary. Alignment `@SQ`
  records and truth VCF `##contig` records must use compatible names and
  lengths. BED contigs and coordinates must exist within that dictionary, and
  BED contigs must also be present in the alignment and, when declared, the
  truth VCF. CRAM/BAM and truth VCF checks read only headers and indexes; they
  do not scan variant or alignment records.

## Required output bundle

Each run must produce this structure under output-dir:

- `raw.vcf.gz`
- `raw.vcf.gz.tbi`
- `normalized.vcf.gz`
- `normalized.vcf.gz.tbi`
- `run_metadata.json`
- `effective_config.yaml`
- `command.sh`
- `stdout.log`
- `stderr.log`
- `resource_usage.jsonl`
- `exit_status.json`

Optional artifacts:

- `raw.g.vcf.gz`
- `raw.g.vcf.gz.tbi`
- `intermediate/`

A caller return code of zero is not sufficient for success. The runner also
requires a non-empty `raw.vcf.gz` and `raw.vcf.gz.tbi`, validates the VCF
header with `bcftools`, and checks the tabix index. It then uses `bcftools norm`
with the declared reference to left-align variants, trim alleles, and split
multiallelic records into `normalized.vcf.gz`, which is compressed, indexed,
and validated like the raw VCF. gVCFs are not normalized because reference
blocks have different semantics; when produced, the raw gVCF and its index are
still validated. Full record validation is intentionally not part of the
default contract because its cost grows linearly with the output size; it may
be added later as an optional exhaustive mode.

`resource_usage.jsonl` must contain one JSON object per sampling point with:

- `timestamp_utc`
- `elapsed_seconds`
- `rss_mb`
- `cpu_percent`
- `process_count`
- `telemetry_source` (`process_tree` or `podman`)

The runner aggregates the wrapper process and all of its descendants for callers
executed in the development container. DeepVariant resource usage is read from
its dedicated Podman container.

## run_metadata.json (minimum fields)

```json
{
  "run_id": "20260603_giab_na12878",
  "sample_id": "NA12878",
  "caller": "freebayes",
  "caller_version": "1.3.6",
  "container_image": "localhost/snp-pipeline:py3.13.12",
  "container_image_id": "93f704a0...",
  "container_image_digest": "sha256:4cfd77af...",
  "configuration_provenance": {
    "manifest": "config/manifests/run.yaml",
    "cli_overrides": {
      "run.caller": {
        "option": "--caller",
        "value": "freebayes"
      }
    }
  },
  "reference_build": "GRCh38",
  "declared_threads": 8,
  "declared_memory_gb": 32,
  "memory_limit_enforced": false,
  "executed_command": [
    "./scripts/run_freebayes.sh",
    "run-pipeline",
    "--reference",
    "/workspace/source/reference/GRCh38.fa"
  ],
  "output_checksum_policy": {
    "algorithm": "md5",
    "enabled": false
  },
  "start_time_utc": "2026-06-03T10:00:00Z",
  "end_time_utc": "2026-06-03T10:05:00Z",
  "duration_seconds": 300,
  "inputs": {
    "reads_bam": {
      "path": "source/reads/sample.cram",
      "size_bytes": 123456789,
      "mtime_ns": 1779443828000000000,
      "checksum": {
        "algorithm": "md5",
        "value": "...",
        "source": "sidecar",
        "verification": "not_rechecked",
        "sidecar": "source/reads/sample.cram.md5"
      }
    }
  },
  "outputs": {
    "raw.vcf.gz": {
      "path": "raw.vcf.gz",
      "size_bytes": 1234567
    },
    "raw.vcf.gz.tbi": {
      "path": "raw.vcf.gz.tbi",
      "size_bytes": 12345
    },
    "normalized.vcf.gz": {
      "path": "normalized.vcf.gz",
      "size_bytes": 1200000
    },
    "normalized.vcf.gz.tbi": {
      "path": "normalized.vcf.gz.tbi",
      "size_bytes": 12345
    }
  }
}
```

The effective configuration records its source manifest and every CLI override.
`resources.memory_gb` is a usable declaration for scheduling and reporting, but
the runner does not enforce it yet and records `memory_limit_enforced: false`.
`resources.threads` is passed automatically to GATK
(`--native-pair-hmm-threads`), DeepVariant (`--num_shards`), and
`join_per_sample` (`--threads`). Explicit caller arguments take precedence.
FreeBayes has no direct multithreading option; parallel FreeBayes execution
requires a separate region-sharding and merge workflow.
Managed caller executions are serialized by a project-wide operating-system
lock under `results/`. A second invocation waits without starting its caller
until the active run, including VCF finalization, has finished.
Telemetry defaults to one sample every 60 seconds. Waiting for the next sample
is interruptible, so a completed caller is collected immediately rather than
waiting for the interval to expire.

Run metadata also records the reference build, declared resources, and executed
command as a JSON list. Variant outputs always include their path and byte size.
When `runtime.calculate_output_checksums` is true, the runner additionally
calculates and records an MD5 for each VCF, gVCF, and index. It defaults to
false because checksum calculation requires a complete additional read of each
output file.

The command runs the caller's wrapper from the toolkit that is running -- the
checkout a study installs editable, or its mount inside the development
container -- never from the study, which carries none of them. Each side
resolves its own copy (`snp_pipeline.toolkit_scripts`). Every record of the
command -- `executed_command`, `command.sh` and the fingerprint below -- names
the wrapper by its place in the toolkit, `./scripts/run_<caller>.sh`, not by
where a machine keeps the toolkit, so a record does not change with the working
directory, the study's own `scripts/`, or the checkout's location. That is the
form every earlier record used. `command.sh` is therefore a record, not a script
to run as it stands from any one directory: its wrapper is relative to the
toolkit's root, while its data paths belong to the study -- `/workspace/<path>`
inside the container for FreeBayes, GATK and join_per_sample, and relative to
the study root for DeepVariant and for the population runners' stages. To run
one again, run it from the study root with `./scripts/` read as the toolkit's
`scripts/` directory.

Caller provenance is mandatory. A run fails before caller execution if its
version or immutable container identity cannot be resolved. The development
wrapper inspects the exact `snp-pipeline-dev` container image and passes its
tag, image ID, and digest into the runner. DeepVariant is inspected before
execution and launched by immutable image ID rather than by its mutable tag.

## Reuse and existing outputs

The runner stores `execution_fingerprint` as a SHA-256 over:

- the caller interface version;
- effective configuration, excluding only `existing_output_policy`;
- input paths, sizes, timestamps, and available checksums;
- caller version and immutable container identity;
- the exact command, as recorded: the wrapper named `./scripts/run_<caller>.sh`.

`runtime.existing_output_policy` controls an existing non-empty output
directory:

- `reuse` (default): return success without writing anything only when
  `exit_status.json` reports success, the fingerprint matches, and required
  VCF/gVCF outputs and indexes pass validation. Otherwise fail.
- `fail`: reject every non-empty output directory.
- `replace`: explicitly remove the existing output directory and start a new
  run.

Changing inputs, effective configuration, caller version, container identity,
or command changes the fingerprint and invalidates reuse. No policy silently
overwrites previous results.

Input provenance always records path, size, and modification time. Existing
checksum sidecars are reused and identified by algorithm and source. The
`verification` field makes explicit that the runner did not recalculate the
checksum. It does not calculate a new checksum for large files implicitly. The
1000 Genomes downloader writes `<file>.md5` only after verifying the downloaded
CRAM against the official ENA MD5.

Checksums for locally supplied inputs may be declared in the manifest:

```yaml
input_checksums:
  reads_bam:
    algorithm: md5
    value: 0123456789abcdef0123456789abcdef
```

Declared checksums take precedence over sidecars and are recorded with
`source: manifest`. If both values exist and differ, input validation fails.

## Error contract

- Non-zero process return code is required on failure.
- `exit_status.json` must always be written.
- `exit_status.json` minimum fields:
  - `success` (bool)
  - `exit_code` (int)
  - `stage` (string)
  - `message` (string)
  - `error_type` (typed exception class, on failure)
  - `error_code` (stable machine-readable code, on failure)
  - `context` (structured paths, fields, commands, or return codes)

Example:

```json
{
  "success": false,
  "exit_code": 2,
  "stage": "input_validation",
  "message": "inputs.reads_bam_bai is missing: source/bam/NA12878.bam.bai",
  "error_type": "InputValidationError",
  "error_code": "INPUT_FILE_MISSING",
  "context": {
    "field": "inputs.reads_bam_bai",
    "path": "source/bam/NA12878.bam.bai"
  }
}
```

All expected failures derive from `PipelineError` and keep human-readable
messages alongside stable codes. Input, caller execution, output validation,
normalization, comparison, and reporting have dedicated exception types.
Wrapped operating-system and subprocess failures retain their original cause
using `raise ... from ...`.

Output validation failures use `stage: "output_validation"` and return a
non-zero runner exit code.

## Adapter mapping strategy

Each caller adapter translates from canonical manifest to native arguments.

- FreeBayes adapter
  - canonical `reference_fasta` -> `-f`
  - canonical `reads_bam` -> positional BAM
- GATK adapter
  - canonical `reference_fasta` -> `-R`
  - canonical `reads_bam` -> `-I`
- DeepVariant adapter
  - canonical `reference_fasta` -> `--ref`
  - canonical `reads_bam` -> `--reads`
  - canonical `params.model_type` required
- join_per_sample adapter
  - maps to selected `pop_var_caller` subcommand contract

## Output naming conventions

Canonical run path:

`results/<run_id>/<caller>/<sample_id>/`

Examples:

- `results/20260603_giab_na12878/freebayes/NA12878/raw.vcf.gz`
- `results/20260603_giab_na12878/gatk/NA12878/raw.vcf.gz`

## Versioning

- This contract is versioned as `caller_interface_version`.
- Initial version: `v1`.
- Breaking changes require a new version and migration note.
