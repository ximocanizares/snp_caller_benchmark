# snp-caller-benchmark

A toolkit for benchmarking germline SNP/INDEL callers — FreeBayes, GATK,
DeepVariant + GLnexus and `join_per_sample` — against truth callsets and
against each other.

This repository holds the **tooling**: caller adapters behind one I/O
contract, metric computation, canonical table builders, and read-only Marimo
dashboards. It holds no data and no study. A specific analysis lives in its
own project and imports this one.

## What it gives you

- **One interface for every caller** (`design/common_caller_interface.md`).
  Each run produces a fixed bundle — normalized VCF, run metadata, effective
  config, command, logs, resource telemetry, exit status — so runs are
  comparable and auditable whichever caller produced them.
- **Metrics with stated semantics**: truth-based accuracy through hap.py,
  Mendelian consistency, repeatability across replicates, coverage
  robustness, and cohort concordance where there is no absolute truth.
- **Canonical tables**, versioned and with machine-readable sidecars.
  Dashboards read those tables and nothing else.
- **SSR genotyping with HipSTR** (`snp_pipeline.hipstr_loci`, `.hipstr`,
  `.hipstr_matrix`) over the loci Pop_var_caller types itself, from HipSTR's
  own image pinned by digest, for a locus-by-locus SSR comparison. HipSTR is
  not a SNP caller: it stays out of the caller interface and the SNP tables.
  `config/hipstr_ssr_genotyping.example.yaml` documents every setting.
- **An SSR benchmark** (`snp_pipeline.ssr_benchmark`, `marimo/ssr_dashboard.py`):
  each locus's length genotype from HipSTR and from every small-variant
  caller, by one stated overlap rule (`snp_pipeline.ssr_genotypes`), against
  the truth, across coverages and between tools, plus hap.py accuracy split
  by typed-region stratum. `config/ssr_benchmark.example.yaml` documents it.

## Using it from an analysis project

```bash
uv add --editable ../snp_caller_benchmark   # while interfaces still move
```

Then declare where that machine keeps its data:

```bash
cp config/machine.example.yaml config/machine.local.yaml
$EDITOR config/machine.local.yaml
uv run python -m snp_pipeline.project_config --check
```

There is deliberately no default layout. Reads, references, region files and
results live in different places on different machines, so the project asks
rather than guesses; a missing configuration is an error that says what to do.

## Caller repeatability

`scripts/run_repeatability.sh` runs every caller three times on one shared
downsampled alignment per sample, and `scripts/build_repeatability_tables.py`
compares the replicates. What is run is the study's run config, made from
`config/repeatability.example.yaml`: the machine-configuration dataset, its
samples, the callers, the one coverage and seed, and each caller's manifest
`params` and `caller_args`. Where the inputs are comes from the machine
configuration: the dataset's reference (and, for join_per_sample, its
`repeat_catalog`), each sample's `confident_bed` and `truth_vcf`, and the
`coverage_alignment` template the shared alignment is read through (and drawn
into from `source_alignment` when it is missing). Run it from the study root,
on the host:

```bash
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" \
  ../snp_caller_benchmark/scripts/run_repeatability.sh --config config/repeatability.run.yaml
```

`--sample` and `--caller` narrow the run config; they cannot add to it.
`--manifests-only` writes the manifests under
`<results>/repeatability/<coverage>x.seed<seed>/manifests/` and runs nothing.

## Dashboards

The Marimo dashboards in `marimo/` read a study's canonical tables under
`results/...`, relative to their working directory. Each launcher serves its
pages read-only (`marimo run`, no token) from the Podman image, with the study
mounted at /workspace and this toolkit beside it. Run it from the study root:

```bash
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/run_population_dashboard.sh
```

| Launcher | Notebook | Container | Port |
| --- | --- | --- | --- |
| `run_trio_dashboards.sh` | `trio_dashboard.py`, `trio_summary_dashboard.py` | `giab-marimo-trio`, `giab-marimo-summary` | 2718, 2719 |
| `run_mendelian_dashboard.sh` | `mendelian_dashboard.py` | `giab-marimo-mendelian` | 2720 |
| `run_repeatability_dashboard.sh` | `repeatability_dashboard.py` | `giab-marimo-repeatability` | 2721 |
| `run_population_dashboard.sh` | `population_dashboard.py` | `giab-marimo-ibs` | 2722 |
| `run_caller_version_dashboard.sh` | `caller_version_dashboard.py` | `giab-marimo-caller-version` | 2723 |

Without `SNP_PIPELINE_WORKSPACE_ROOT` a launcher mounts this toolkit, which
holds no results. `SNP_PIPELINE_IMAGE` selects the image and
`GIAB_DASHBOARD_HOST` the advertised host; each port has its own variable,
named at the top of the script. A launcher replaces its own containers and no
others. `run_population_dashboard.sh` also passes on every `IBS_DASHBOARD_*`
variable that is set, such as `IBS_DASHBOARD_ROOT` (relative to the study) to
show a results tree other than `results/ibs_population_benchmark`.

## Development

```bash
uv run --extra dev pytest        # the suite runs with no data present
uv run --extra dev ruff check .
```

That the tests pass on an empty tree is the contract: a toolkit that needs
one machine's files is not a toolkit. `tests/test_no_machine_paths.py` fails,
naming file and line, if a machine's path (`/home/...`, `/media/...`,
`/mnt/...`, `/Users/...`, `C:\Users\...`, `~/devel/...`) is written back into
`src/`, `scripts/`, `marimo/` or the example configurations, which use
`/path/to/...` placeholders. Locations come from the machine configuration or
from required arguments; none has a machine's path as its default.

Real caller runs need the Podman image, which carries samtools, bcftools,
freebayes, GATK, GLnexus and Rust. The container is started from the study
that owns the run:

```bash
SNP_PIPELINE_WORKSPACE_ROOT=<study> ./scripts/container.sh up
```

It mounts the study at /workspace and this toolkit beside it, plus whatever
the study's `config/machine.local.yaml` declares under `container`: the
join_per_sample_vcfs checkout (`join_repo`) and data disks with their
writable outputs (`data_mounts`). See `config/machine.example.yaml`; nothing
is mounted by default.

The image is built from this repository's `Containerfile`, with this
repository as the build context, whatever the study: `up` builds it when it is
missing, and `./scripts/container.sh build` rebuilds it. It is labelled with
the commit it was built from (`org.opencontainers.image.revision`) and with
whether tracked files had uncommitted changes
(`snp-caller-benchmark.tree-dirty`). The study's own lock is applied when the
container starts.
