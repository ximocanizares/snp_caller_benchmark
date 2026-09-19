# Common Caller Contract Roadmap

This roadmap tracks the remaining work required to fully implement
`common_caller_interface.md`.

## 1. Input and output validation

- [x] Verify that every declared input exists, is a regular file, is readable,
      and is non-empty.
- [x] Validate reference, alignment, index, and optional BED inputs before
      starting a caller.
- [x] Validate alignment read groups and require their sample name to match
      `run.sample_id`.
- [x] Validate contig names and lengths across the FASTA index, alignment
      header, BED regions, and optional truth VCF header/index.
- [x] Require a non-empty, readable `raw.vcf.gz` after successful execution.
- [x] Require and validate `raw.vcf.gz.tbi`.
- [x] Generate and validate an indexed, left-aligned, split-multiallelic
      `normalized.vcf.gz`.
- [x] Validate optional gVCF artifacts when they are produced.
- [x] Fail with `stage: input_validation` or `stage: output_validation` and an
      actionable message.

## 2. Complete provenance

- [x] Record `caller_interface_version`.
- [x] Require and record a non-empty caller version.
- [x] Record the container image tag, immutable image ID, and repository digest.
- [x] Reuse available input checksums, including official MD5 values, without
      re-reading large alignment files during each caller execution.

## 3. Effective configuration

- [x] Record the source manifest and CLI overrides explicitly.
- [x] Keep the declared memory limit usable and record that it is not enforced.
- [x] Make the telemetry sampling interval configurable, with a 60-second
      default that does not delay process completion.

## 4. Additional run metadata

- [x] Record reference build, declared threads, and declared memory.
- [x] Include the executed command in JSON metadata.
- [x] Record output sizes and optionally calculate MD5 checksums.

## 5. Typed errors

- [x] Add a project exception hierarchy.
- [x] Use input, execution, output, normalization, comparison, and reporting
      error types at their respective boundaries.
- [x] Chain original causes with `raise ... from ...`.
- [x] Use typed configuration and data-acquisition errors instead of raw
      `FileNotFoundError`, `KeyError`, `OSError`, or `CalledProcessError`.

## 6. Reproducible and resumable execution

- [x] Detect complete reusable runs.
- [x] Invalidate cached outputs when inputs, configuration, or caller version
      changes.
- [x] Prevent silent overwriting of previous runs.
