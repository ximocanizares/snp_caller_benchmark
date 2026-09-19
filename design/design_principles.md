## Design Principles (Python-first)

These principles guide the design and implementation of a SNP-caller
analysis pipeline, from input validation to final benchmarking reports.
When a decision is not fully specified, apply these principles in order.

### Language policy

- Team communication may be in Spanish.
- All project artifacts must be in English: documentation, source code,
  comments, CLI help text, logs, and reports.

### Development process policy

- Development follows Test-Driven Development (TDD).
- New behavior starts with a failing test, then minimal implementation,
  then refactoring.
- Bug fixes must include a regression test that fails before the fix.

### Configuration policy

- All runtime parameters must be configurable through a configuration file.
- The configuration file must declare the default value used for each
  parameter.
- CLI flags may override config values, but the effective value must be
  recorded in run metadata.

### Data directories policy

- `source/` stores original input datasets and must be treated as read-only.
- `data/` stores project-generated datasets derived from `source/`.
- `results/` stores final reports, metrics, and exported analysis outputs.
- `source/`, `data/`, and `results/` must not be committed to Git.

### Execution environment policy

- Project scripts are executed inside a Podman container.
- The automation agent is allowed to run commands inside the container.
- Any execution outside the container requires explicit user confirmation.

### Technology stack policy

- The implementation language is Python.
- Target runtime version is Python 3.13.12.
- Dependency and environment management is handled with uv.
- Exploratory analysis and interactive reports use marimo notebooks.
- Project code must keep a clear boundary between production modules and
  exploratory notebook code.

### 1) Clarity over cleverness

- Code must be easy to read for someone new to the project.
- Use explicit names and avoid opaque abbreviations.
- Avoid magic numbers by using named module-level constants.
- Add short comments to explain why when it is not obvious.

### 2) Explicit behavior

- Do not introduce silent defaults.
- Every normalization and filtering rule must be documented.
- Any option that can change biological interpretation must be exposed in
  the CLI or config file.
- Hidden or hardcoded parameters are not allowed.

### 3) Fail fast with context

- Invalid inputs (broken VCF, inconsistent samples, incompatible contigs,
  malformed reference metadata) must fail with explicit errors.
- Error messages must be actionable and include file plus record context.
- Do not continue in best-effort mode when comparability is at risk.

### 4) Reproducibility by default

- Runs must be deterministic for identical inputs and parameters.
- Processing order must be stable.
- Reports must include run metadata: software versions, parameters,
  reference build, and execution timestamp.

### 5) Provenance and traceability

- Every output artifact must be traceable to exact inputs and configuration.
- Intermediate files must use predictable names and directory structure.
- Keep machine-readable metadata (JSON) alongside human-readable summaries.

### 6) Separate pure logic from I/O

- Domain logic must not depend on filesystem access.
- Recommended shape:
  1. CLI/I/O layer: parse arguments, open files, validate paths
  2. Domain layer: normalize, compare, and score variants
  3. Reporting layer: write TSV/JSON/plots and run summary
- This separation improves testability and maintainability.

### 7) Minimize coupling to external libraries

- Parsing and plotting libraries should stay in boundary adapters.
- Internal domain code should use project-owned models (for example,
  dataclasses), not raw third-party objects across the full flow.
- Library replacements should affect only one layer.

### 8) Typed errors in Python

- Define a project exception hierarchy (for example,
  SnpPipelineError, InputValidationError, NormalizationError,
  ComparisonError, ReportingError).
- Chain root causes using raise ... from ... .
- Avoid broad except Exception outside CLI boundaries.

### 9) Benchmarking semantics are first-class

- Metrics definitions must be explicit and versioned.
- Distinguish clearly between SNP-only and all-variant metrics.
- Any matching strategy (position-only, allele-aware, normalized match)
  must be named and documented in outputs.

### 10) Incremental and resumable execution

- Long-running steps must be split into idempotent stages.
- Stages should support skipping completed outputs when inputs are unchanged.
- Cache usage must never hide parameter changes.

### 11) Test strategy aligned with scientific risk

- Unit tests cover normalization, matching, and metric calculations.
- Integration tests validate end-to-end behavior on small fixtures.
- Regression tests protect historical edge cases and prior bug fixes.

### 12) Logging and observability

- Use structured and readable logging (INFO default, DEBUG optional).
- Each run must emit:
  - inputs used
  - active parameters
  - variants read/compared/filtered counts
  - discrepancy and metric summaries
  - warnings about dropped or ambiguous records

### 13) Naming and structure conventions

- Modules: snake_case
- Functions and variables: snake_case
- Classes, dataclasses, and exceptions: PascalCase
- Constants: UPPER_SNAKE_CASE
- Suggested layout:
  - src/snp_pipeline/cli.py
  - src/snp_pipeline/io/
  - src/snp_pipeline/domain/
  - src/snp_pipeline/report/
  - tests/

### 14) Change acceptance criteria

- No change is accepted without:
  - tests added or updated first (TDD evidence in commit history)
  - relevant tests passing
  - documented output impact
  - updated error handling when applicable
  - update notes for metric or behavior changes
