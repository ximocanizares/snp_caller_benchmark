# How each workflow runs

This directory documents *how* the toolkit's workflows run: for each one, the
commands, the inputs (which machine-configuration keys and which run-config
files), the outputs, and the order of the steps. *What* a particular study runs
-- its samples, regions, coverages, run configs and launchers -- belongs to that
study and is documented there.

| Workflow | Document |
| --- | --- |
| External programs, images, versions; where the datasets come from | [requirements.md](requirements.md) |
| The development container | [container.md](container.md) |
| The caller interface: manifests and wrappers | [callers.md](callers.md) |
| Downloading reference data and the 1000 Genomes CRAMs | [downloads.md](downloads.md) |
| Preparing inputs: regions, stratification sets, sampled detail regions, coverage subsamples, regional CRAMs and VCFs | [input_preparation.md](input_preparation.md) |
| GIAB coverage benchmark: run config schemas v1 and v2, calling the coverage matrix, hap.py, accuracy tables, per-stratum accuracy, the quality table as Parquet and its TSV export, detail draws (tier 2) | [giab_coverage_benchmark.md](giab_coverage_benchmark.md) |
| Running a study's sweep of caller runs: host or container, resume, live runs | [caller_sweeps.md](caller_sweeps.md) |
| Mendelian consistency of a trio | [mendelian.md](mendelian.md) |
| Trio summary tables (the joint summary and its Pareto) | [trio_summary.md](trio_summary.md) |
| Caller repeatability | [repeatability.md](repeatability.md) |
| SSR genotyping with HipSTR and the SSR benchmark | [ssr_hipstr.md](ssr_hipstr.md) |
| Comparing two versions of a caller | [caller_version_comparison.md](caller_version_comparison.md) |
| Tracing pop_var_caller's INDEL errors | [indel_error_trace.md](indel_error_trace.md) |
| Population (cohort) benchmark, its rebuild order, and renormalization | [population.md](population.md) |
| Regional imputation input bundle | [regional_imputation_inputs.md](regional_imputation_inputs.md) |
| Dashboards, HTML exports and the export audit | [dashboards.md](dashboards.md) |

Starting a new study and setting up a machine are in the toolkit's
[README](../README.md#starting-a-study).

## Conventions in these documents

**Layout.** A study sits beside the toolkit checkout, which is named
`snp_caller_benchmark`:

```text
<parent>/
  snp_caller_benchmark/   the toolkit
  <study>/                a study: config/, scripts/, source/, data/, results/
```

Every command is run **from the study root**, and names the toolkit as
`../snp_caller_benchmark`. Relative paths in commands and configurations
resolve against the study root (or, inside the container, against
`/workspace`, which is the study root mounted).

**Where a command runs.** Two forms appear:

```bash
# On the host, with the study's own environment (uv sync).
uv run python ../snp_caller_benchmark/scripts/<script>.py ...

# Inside the development container (container.md), which carries samtools,
# bcftools, freebayes, GATK, GLnexus and Rust.
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/<script>.py ...
```

Each workflow says which form its steps take. Stages that start callers run on
the host: the caller wrappers hand freebayes, GATK, GLnexus and
pop_var_caller to the container with `podman exec` and start DeepVariant and
HipSTR with `podman run` of their own images, and the container has no podman.
Pure table builders run in either place; the commands below show the form the
reference study uses. Most `scripts/<name>.py` are thin entry points over a
module, so `python -m snp_pipeline.<module>` runs the same code;
`run_coverage_benchmarks.py`, `run_coverage_robustness_callers.py`,
`build_false_negative_snps.py`, `build_caller_version_comparison.py` and
`audit_dashboard_exports.py` carry their own command line and run only as
scripts.

**Placeholders.** `<study>`, `<sample>`, `<caller>`, `<run_id>` and the like
are yours to fill. Machine-configuration keys are written as YAML paths, e.g.
`references.<name>.fasta` or `datasets.<dataset>.samples.<sample>.truth_vcf`.

**Two kinds of configuration.**

- The **machine configuration**, `<study>/config/machine.local.yaml`
  (gitignored; from the toolkit's [`config/machine.example.yaml`](../config/machine.example.yaml)),
  says *where* this machine keeps references, datasets, region files and
  results. `SNP_PIPELINE_CONFIG` overrides its location, and most CLIs take
  `--config` or `--machine-config` for it.
- A **run config**, `<study>/config/<name>.yaml` (committed), says *what* an
  experiment measures. The toolkit ships one example per workflow in
  `config/*.example.yaml`; a study copies and pins them.

**Every command here was checked** against the CLI it names (`--help`) when it
was written, and `tests/test_docs_commands.py` keeps it so: it fails if a
document names a toolkit script or module that does not exist, an option its
parser does not accept, or an example configuration the toolkit does not ship.
