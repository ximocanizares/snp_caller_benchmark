# CLAUDE.md

Guidance for Claude Code in the `snp-caller-benchmark` toolkit.

## Language policy

- Team communication (chat) may be in Spanish.
- All project artifacts must be in English: documentation, source code,
  comments, CLI help text, logs, reports, commit messages.

## What this is

A toolkit for benchmarking germline SNP/INDEL callers. It holds tooling, not
data and not a study: caller adapters behind one I/O contract, metric
computation, canonical table builders, and read-only Marimo dashboards.

A specific analysis lives in its own project and imports this one. The first
such project is `test_giab_1000` (GIAB trio, 1000 Genomes IBS cohort, and
regional input preparation for a downstream imputation study).

**The contract is that this repository runs its tests on an empty tree.** No
`source/`, no `data/`, no `results/`, no machine configuration. If a change
needs one of those to pass, the change belongs in an analysis project.

## Layout

- `src/snp_pipeline/` — the library. Flat modules for pipeline stages plus
  `benchmark/` (metric computation) and `reporting/` (tables, figures,
  exports). The `pop_*` modules are cohort-benchmark machinery.
- `scripts/` — thin CLI entry points over a `main()` in `src/`.
- `marimo/` — read-only dashboards. **No VCF/BAM parsing in notebooks**; they
  read precomputed canonical TSV tables only.
- `tests/` — pytest, one file per module.
- `design/` — the tool's contract: `design_principles.md` (normative) and
  `common_caller_interface.md`.
- `docs/` — how each workflow runs: commands, inputs, outputs, order of
  steps. `tests/test_docs_commands.py` fails when a documented command names a
  script, module, option or example config that does not exist, so a CLI
  change updates its document in the same commit.
- `config/` — schemas and examples only. Real configurations belong to the
  analysis project that owns them.
- `templates/study/` — the skeleton `scripts/new_study.sh <dir>`
  (`snp_pipeline.new_study`) makes a new study from, beside this checkout.
  `tests/test_new_study.py` bootstraps one end to end.

## Two machines, one repository

One machine develops, one runs the analyses. Their reads, references, region
files and results live in different places, so **no path to data may be
written into the source**. Each machine declares its own layout in the study's
`config/machine.local.yaml` — gitignored — from this toolkit's
`config/machine.example.yaml`. From a study's root:

```bash
cp ../snp_caller_benchmark/config/machine.example.yaml config/machine.local.yaml
$EDITOR config/machine.local.yaml
uv run python -m snp_pipeline.project_config --check
```

A study sits beside this checkout, which must be named `snp_caller_benchmark`:
its lock names the toolkit as `../snp_caller_benchmark`, and the container
mounts the toolkit at `/snp_caller_benchmark` for that path to resolve. The
README's "Starting a study" walks through making one.

There is deliberately no default layout: a project that guesses one silently
runs a machine's paths on another. A missing configuration is an error that
says what to do. `SNP_PIPELINE_CONFIG` overrides the location.

Code asks `snp_pipeline.project_config` for paths:

```python
from snp_pipeline.project_config import load_machine_config, results_root

machine = load_machine_config(args.config)   # CLIs take --config
machine.require_existing()                   # fail now, not mid-run
reference = machine.reference("grch38_giab")
bed = machine.dataset("giab_trio").sample("HG002")["confident_bed"]
table = results_root("trio_benchmark", "tables", "accuracy.tsv")
```

Region files are data and live outside git. What a commit still records is
*which* regions an experiment measured: `config/intervals.manifest.yaml`
pins each one's SHA-256 and extent, and `--check` verifies them. A region
file whose checksum stops matching is a different experiment, not a corrected
one — bump the manifest entry in the same commit that regenerated it.

What is never a default is a machine-specific absolute location: a data disk,
a home directory, a checkout beside this one. Such a location comes from the
machine configuration or, where the configuration does not model it -- where a
one-off download or extraction writes, say -- from a required argument, and
leaving it out fails naming what to pass. A default relative to the workspace,
such as `results/<experiment>/...` or `data/...`, is fine: it resolves inside
the study that runs it (`SNP_PIPELINE_WORKSPACE_ROOT`, or the working
directory), never against the toolkit's own tree. join_per_sample runs the
image's `pvc` and records the commit the image compiled it from. A
join_per_sample_vcfs checkout, `container.join_repo`, is still read by the
indel-error trace and the HipSTR locus panel: they take it from what the
container mounts at /opt/join_per_sample_vcfs, refuse to run when it mounts
nothing there, and only check `SNP_PIPELINE_JOIN_REPO` against it.

`test_no_machine_paths.py` guards the rule across the tracked source (`src/`,
`scripts/`, `marimo/`, `config/*.example.yaml`; a walk of the same paths
outside git): it fails, naming file and line, on a path starting `/home/`,
`/media/`, `/mnt/` or `/Users/` (not inside a URL), on `C:\Users`, on
`${HOME}/devel`, `$HOME/devel` or `~/devel`, and on a symlink to any of them.
Examples use `/path/to/...` placeholders.
`test_run_coverage_robustness_callers.py` and `test_repeatability_runner.py`
also fail if a study-relative data path reappears in those launchers. Tests
declare their own layout through the `machine` fixture in `tests/conftest.py`
rather than asserting against whichever machine runs them.

## Core contracts

- **Common caller interface** (`design/common_caller_interface.md`, v4):
  every caller runs through `scripts/run_caller.sh` with a manifest and
  produces a fixed output bundle (`raw.vcf.gz`, `normalized.vcf.gz`,
  `run_metadata.json`, `effective_config.yaml`, `command.sh`, `stdout.log`,
  `stderr.log`, `resource_usage.jsonl`, `exit_status.json`). Exit code 0 is
  not sufficient; the runner validates the VCF, the tabix index, and
  re-normalizes with `bcftools norm`.
- **Canonical tables**: builders write versioned TSV plus a
  `.metadata.json` sidecar. Dashboards consume those tables, nothing else.
- **Schema versions**: table schemas carry explicit version strings (e.g.
  `ibs-cnv-intervals-v1`). Changing a schema means bumping the version.
- **Pinned inputs**: what an experiment measured is pinned where it is
  defined, not in toolkit code. A region file's SHA-256 and extent live in the
  study's `config/intervals.manifest.yaml`, which `--check` and the runners
  that read a BED verify, refusing a mismatch; a run config pins its cohort
  (e.g. `expected_sample_count`, `expected_regions_sha256`). Launchers that
  pin one cohort's samples, BEDs and coverages belong to the study that owns
  it (`test_giab_1000/scripts/run_trio_common_100.sh`, for one), not here.
  Treat those values as part of the experiment definition: if an input
  legitimately changes, update them in the same commit.

## Development process

- **TDD is mandatory.** New behavior starts with a failing test; bug fixes
  start with a regression test that fails before the fix.
- No change is accepted without: tests added/updated first, relevant tests
  passing, documented output impact, updated error handling.
- Follow `design/design_principles.md` when a decision is underspecified:
  explicit behavior over silent defaults, fail fast with actionable context,
  determinism, provenance on every artifact, pure logic separated from I/O,
  typed errors from `snp_pipeline.errors`.

## Running things

The suite runs with no data present — that is the contract:

```bash
.venv/bin/python -m pytest -q
.venv/bin/python -m ruff check .
```

Or through uv (use the project cache dir to avoid re-downloads):

```bash
UV_CACHE_DIR=/tmp/giab-uv-cache uv run --extra dev pytest
UV_CACHE_DIR=/tmp/giab-uv-cache uv run --extra dev ruff check .
```

Real caller runs go inside the Podman dev container (`snp-pipeline-dev`),
which bundles samtools, bcftools, freebayes, minimap2, GATK, GLnexus,
pop_var_caller (`pvc`, built from one commit) and Rust, each pinned
(`docs/container.md`). It
mounts a study, not this repository, at /workspace, and is started from that
study's root:

```bash
SNP_PIPELINE_WORKSPACE_ROOT=<study> ./scripts/container.sh up
./scripts/container.sh test
```

Besides the study and this toolkit (at `/<its directory name>`), `up` mounts
only what the study's `config/machine.local.yaml` declares in its optional
`container` section (see `config/machine.example.yaml`): `join_repo`, the
join_per_sample_vcfs checkout, at /opt/join_per_sample_vcfs; and
`data_mounts`, data disks read-only at their own paths with the `writable`
outputs inside them. Nothing is mounted by default; a declared path that is
absent is an error naming its key, and `--check` validates the section too.
`up` reads it with the study's `.venv`, and reuses an existing container
only if it mounts the same; otherwise run `down`, then `up`.

The image is built from this repository, whatever the workspace: its
`Containerfile`, with its root as the build context (`build`, or `up` when the
image is missing). A study cannot be the context, because its lock names this
toolkit as `../snp_caller_benchmark`, outside it; the study's lock is applied
when the container starts, by the entrypoint's `uv sync --frozen` in
/workspace, unless the container is started with `UV_NO_SYNC` set: then the
image's own environment, the toolkit's lock, is used as built, with no
network. The image is labelled `org.opencontainers.image.revision` with
this checkout's HEAD and `snp-caller-benchmark.tree-dirty` with whether
tracked files differed from it (`not-a-git-checkout` for both outside a
checkout), so the image id a run record measures leads back to a commit.

`design/design_principles.md` states that pipeline scripts run inside the
container and that execution outside it needs explicit user confirmation.
Running the *unit test suite* on the host venv is established practice and
does not need confirmation; running *callers or long benchmark jobs* on the
host does.

Known environment drift, worth checking before a real run:

- A fresh machine needs the dev container built
  (`SNP_PIPELINE_WORKSPACE_ROOT=<study> ./scripts/container.sh up`,
  Python 3.13.12 + OpenJDK 21 + Rust) and a repeat catalog per reference
  (`pvc repeat-catalog`, ~6 min each). The catalog binds to its
  exact reference and is **not** portable between machines with different
  ones, so it is built locally and lives under `data/`.
- `tests/test_happy_integration.py` is skipped unless `HAPPY_BIN` points at a
  real hap.py install.
- `tests/test_pop_happy_integration.py` (the population benchmark's hap.py
  stage) is skipped unless `SNP_PIPELINE_TEST_HAPPY_IMAGE` names hap.py's
  image by digest (`docker.io/jmcdani20/hap.py@sha256:0812d37e...`, pulled
  first), with podman and bcftools on `PATH`; its containers are named
  `pop-happy-test-*` (`SNP_PIPELINE_TEST_CONTAINER_PREFIX` overrides).

## Conventions

- Modules/functions/variables `snake_case`, classes and exceptions
  `PascalCase`, constants `UPPER_SNAKE_CASE`. No magic numbers.
- `ruff`, line length 100, target py313.
- Long-running stages must be idempotent and resumable; caching must never
  hide a parameter change (see the execution fingerprint in
  `run_caller.py`).
