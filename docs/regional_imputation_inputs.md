# Regional imputation input bundle

A versioned data bundle for a separate imputation project: each sample's CRAM
over a set of regions, at its source coverage and downsampled to a list of
target coverages and seeds, plus the population's biallelic SNPs over the same
regions, with manifests, checksums and provenance. Imputation itself is out of
scope.

## Inputs

A run config (`schema_version: ibs-regional-imputation-inputs-config-v3`) in
the study's `config/`;
[`config/regional_imputation_inputs.example.yaml`](../config/regional_imputation_inputs.example.yaml)
is an example. Its keys are:

| Key | Meaning |
| --- | --- |
| `inputs.source_cram_dir` | the whole-genome CRAMs: every `*.final.cram` in it, each with its `.crai`; the sample is the name without `.final.cram`, and must be every read group's `SM` |
| `inputs.coverage_manifest` | each CRAM's source coverage (a `random_coverage_manifest.tsv`, [input_preparation.md](input_preparation.md#a-random-coverage-per-alignment)); its samples must be exactly the CRAMs', and each source coverage above every target |
| `inputs.reference_fasta` | the reference the CRAMs are encoded against, with its `.fai` |
| `inputs.vcf_dir` | `{dataset, template}`: a template of the machine configuration naming the per-chromosome callset directory, e.g. `datasets.<dataset>.templates.chromosome_vcf_dir` |
| `inputs.vcf_pattern` | the callset file name, with `{chrom}` |
| `inputs.expected_sample_count` | the number of `*.final.cram` the directory must hold, exactly |
| `regions.core_bed`, `regions.processing_bed` | the core regions and the processing regions around them, by region id (fourth column) |
| `regions.expected_region_count` | how many regions each BED holds, exactly |
| `regions.processing_length_bp`, `regions.core_length_bp` | each processing region's length and its core's, centred in it: a flank of `(processing - core) / 2` on either side |
| `output_root` | the bundle's directory |
| `output_prefix` | what the cohort-wide files are named with (`<prefix>.samples.tsv`, `<prefix>.regions.biallelic_snps.vcf.gz`, ...) |
| `sampling.coverages_x`, `sampling.seeds` | the downsampled targets |
| `runtime` | `jobs`, `samtools_threads_per_job`, `bcftools_threads`, `max_total_threads`, `coverage_relative_tolerance` |
| `tools` | `samtools`, `bcftools`, `bgzip`, `tabix` |

Relative paths resolve against `--project-root` (default: the working
directory). The machine configuration is `--machine-config`, else
`SNP_PIPELINE_CONFIG`, else `<project-root>/config/machine.local.yaml`.

The regions are checked against those keys: exactly
`regions.expected_region_count` of them in each BED, with the same ids, each
processing region `processing_length_bp` long with its `core_length_bp` core
centred in it, in reference order and not overlapping. A v2 run config, which
left the count, the lengths and the prefix to the toolkit (6, 4 Mb, 2 Mb,
`IBS.157`), is refused with what to add.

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
- `crams` and `snps` run the two halves independently; `all` runs both and
  then `verify`. After `crams` or `snps` alone, `manifests/dataset.json` says
  `complete: false`: finish with `verify`.
- `verify` audits the bundle's outputs. It is not read-only: like every stage
  but `preflight` it takes the lock, writes the log, clears interrupted
  artifacts, rewrites the samples table, `effective_config.yaml` and (if they
  changed) the BED copies, and on success rewrites `dataset.json`.

`--jobs`, `--samtools-threads` and `--bcftools-threads` override the run
config's budget: `jobs x samtools threads` may not exceed `max_total_threads`,
and neither may the bcftools threads on their own. An output is reused only
when it validates and its fingerprint (source, reference, BED, target, seed,
parameters) matches; one whose fingerprint does not match is refused
(`REGIONAL_OUTPUT_STALE`) rather than rebuilt, unless `--force-crams` or
`--force-snps` is given for its half. A lock in the output root keeps two runs apart, and the
log goes to `logs/prepare_ibs_regional_inputs.log` there. When the output root
is on a data disk, declare it as `writable` in `container.data_mounts`.

## Outputs

Under `output_root`: `beds/` (the two BEDs), `samples/<prefix>.samples.tsv`, and the CRAMs, each
with its `.crai` and a `.metadata.json`:
`crams/source_actual/<sample>.source_actual.regions.cram` at the source
coverage and `crams/<label>/seed_<seed>/<sample>.<label>.seed<seed>.regions.cram`
per target (labels look like `0p5x`, `10x`); `truth/` (the
biallelic SNPs over the regions, `<prefix>.regions.biallelic_snps.vcf.gz`, the
variable subset, a sites table and the VCF's sample list), and `manifests/`:
`crams.tsv`,
`cram_interval_coverage.tsv`, `snps.json`, `effective_config.yaml` and
`dataset.json`.
