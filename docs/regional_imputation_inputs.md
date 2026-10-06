# Regional imputation input bundle

A versioned data bundle for a separate imputation project: each sample's CRAM
over a set of regions, at its source coverage and downsampled to a list of
target coverages and seeds, plus the population's biallelic SNPs over the same
regions, with manifests, checksums and provenance. Imputation itself is out of
scope.

## Inputs

A run config (`schema_version: ibs-regional-imputation-inputs-config-v2`) in
the study's `config/`. The toolkit ships no example of it yet; its keys are:

| Key | Meaning |
| --- | --- |
| `inputs.source_cram_dir` | the whole-genome CRAMs |
| `inputs.coverage_manifest` | each CRAM's source coverage (a `random_coverage_manifest.tsv`, [input_preparation.md](input_preparation.md#a-random-coverage-per-alignment)) |
| `inputs.reference_fasta` | the reference the CRAMs are encoded against, with its `.fai` |
| `inputs.vcf_dir` | `{dataset, template}`: a template of the machine configuration naming the per-chromosome callset directory, e.g. `datasets.<dataset>.templates.chromosome_vcf_dir` |
| `inputs.vcf_pattern` | the callset file name, with `{chrom}` |
| `inputs.expected_sample_count` | the cohort size the inputs must hold |
| `regions.core_bed`, `regions.processing_bed` | the core regions and the processing regions around them, by region id (fourth column) |
| `output_root` | the bundle's directory |
| `sampling.coverages_x`, `sampling.seeds` | the downsampled targets |
| `runtime` | `jobs`, `samtools_threads_per_job`, `bcftools_threads`, `max_total_threads`, `coverage_relative_tolerance` |
| `tools` | `samtools`, `bcftools`, `bgzip`, `tabix` |

Relative paths resolve against `--project-root` (default: the working
directory). The machine configuration is `--machine-config`, else
`SNP_PIPELINE_CONFIG`, else `<project-root>/config/machine.local.yaml`.

The regions are checked strictly, as the one study that uses this needs them:
exactly six, each processing region 4 Mb with its 2 Mb core centred in it
(1 Mb either side), in reference order and not overlapping. The output names
also carry that study's cohort (`IBS.157.*`).

## Run

In the container, from the study root; each stage is resumable:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/prepare_pop_regional_imputation_inputs.py \
  --config config/<regional inputs>.yaml preflight
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/prepare_pop_regional_imputation_inputs.py \
  --config config/<regional inputs>.yaml all
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/prepare_pop_regional_imputation_inputs.py \
  --config config/<regional inputs>.yaml verify
```

- `preflight` is read-only and reports the plan.
- `crams` and `snps` run the two halves independently; `all` runs both.
- `verify` audits an existing bundle without modifying it.

`--jobs`, `--samtools-threads` and `--bcftools-threads` override the run
config's budget (their product may not exceed `max_total_threads`);
`--force-crams` and `--force-snps` rebuild one half. An output is reused only
when it validates and its fingerprint (source, reference, BED, target, seed,
parameters) matches. A lock in the output root keeps two runs apart, and the
log goes to `logs/prepare_ibs_regional_inputs.log` there. When the output root
is on a data disk, declare it as `writable` in `container.data_mounts`.

## Outputs

Under `output_root`: `beds/` (the two BEDs), `samples/`, `crams/<coverage
label>/` (one CRAM per sample and cell, with its index), `truth/` (the
biallelic SNPs over the regions, the variable subset, a sites table and the
VCF's sample list), and `manifests/`: `crams.tsv`,
`cram_interval_coverage.tsv`, `snps.json`, `effective_config.yaml` and
`dataset.json`.
