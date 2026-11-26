# SSR genotyping with HipSTR, and the SSR benchmark

HipSTR genotypes the SSR loci Pop_var_caller types itself, at full coverage
and at each downsampled coverage, so its length genotypes can be compared locus
by locus with those of the small-variant callers and with the truth. HipSTR is
not a SNP caller: it stays out of the caller interface and the SNP tables.

This page is the per-sample benchmark tied to a truth set with confident
regions (the GIAB trio). For a cohort -- HipSTR over every sample of a
population run config at once, and the same length rule applied per sample
to the truth and to every cohort caller -- see
[population.md](population.md#microsatellites-hipstr-and-the-ssr-length-genotypes).

## Order of the steps

1. The GIAB coverage benchmark's runs and its coverage run config
   ([giab_coverage_benchmark.md](giab_coverage_benchmark.md)), which is the
   results layout both run configs here name.
2. Build each sample's HipSTR loci (`build_hipstr_loci.py`).
3. Run the HipSTR matrix (`run_hipstr_matrix.py`).
4. Build the SSR benchmark tables (`build_ssr_benchmark_tables.py`).
5. The SSR dashboard, `run_ssr_dashboard.sh` ([dashboards.md](dashboards.md#launchers)).

## Inputs

Two run configs, each copied from the toolkit's example into the study's
`config/`:

- [`config/hipstr_ssr_genotyping.example.yaml`](../config/hipstr_ssr_genotyping.example.yaml)
  (`hipstr-ssr-genotyping-config-v2`): `results_layout` (the coverage run
  config, relative to this file), the dataset and samples, `regions_field`
  (the per-sample BED the loci are typed over), the full-coverage cell and its
  `alignment_field`, the optional downsampled cells and their
  `alignment_template`, the loci build (`loci.directory`, the
  `type-regions` thresholds, the container that runs it), HipSTR's image
  pinned by digest and every parameter that can change a genotype, and
  `outputs.matrix_directory`.
- [`config/ssr_benchmark.example.yaml`](../config/ssr_benchmark.example.yaml)
  (`ssr-benchmark-config-v2`): `results_layout`, the dataset and samples,
  `regions_field`, the truth (`vcf_field`, `confident_bed_field`, a `label`),
  the coverage cells, the tools compared, `loci.directory`, the FILTER values
  that count, and `outputs.directory`.

From the machine configuration: the dataset's reference (`fasta`, and its
`repeat_catalog`, which `type-regions` reads), each sample's fields named
above (for example `confident_bed`, `source_alignment`, `truth_vcf`,
`noinconsistent_bed`) and the `coverage_alignment` template; the data root
the loci go under and the results root the runs go under; and
`container.join_repo`, the Pop_var_caller checkout the development container
mounts.

## Build the loci

From the study root, on the host, with the development container up (it runs
`pop_var_caller type-regions` there):

```bash
uv run python ../snp_caller_benchmark/scripts/build_hipstr_loci.py \
  --run-config config/<hipstr genotyping>.yaml
```

For each sample it types the regions of its BED, keeps the `ssr_locus` rows,
converts them to HipSTR's 1-based inclusive region format, and checks every
locus against the BED (a locus that straddles its edge is excluded and listed)
and against the reference's own bases. Every other row kind is counted, with
its bases and the reason it cannot be a HipSTR region, in the loci manifest.
The outputs, under `<data>/<loci.directory>/<SAMPLE>/`, are published only once
every check passes. The build does not check the BEDs against
`config/intervals.manifest.yaml` (it records each BED's sha256): run
`uv run python -m snp_pipeline.project_config --check` first.

- `--sample` restricts the build; `--force` replaces regions files whose loci
  would change.
- `--pop-var-caller-repo` names the host checkout; by default it is the one
  the container mounts at `/opt/join_per_sample_vcfs`, and
  `container.join_repo` and `SNP_PIPELINE_JOIN_REPO`, if set, must name the
  same.

## Run HipSTR

```bash
uv run python ../snp_caller_benchmark/scripts/run_hipstr_matrix.py \
  --run-config config/<hipstr genotyping>.yaml --check-only
uv run python ../snp_caller_benchmark/scripts/run_hipstr_matrix.py \
  --run-config config/<hipstr genotyping>.yaml
```

On the host: HipSTR runs from its own image with `podman run`, and the run
refuses an image whose digest differs from the run config's. `--check-only`
writes the manifests and reports what each run would do, running and clearing
nothing. A run lands beside the callers' runs of its cell:
`<results>/coverage_<label>.seed<seed>/hipstr/<SAMPLE>/` for a downsampled
cell, and the full-coverage arm's `run_directory` for the full-coverage one;
the matrix log and run table go to `<results>/<outputs.matrix_directory>/`.
Running it again resumes: successes are skipped, failures cleared and retried;
`--force` redoes successes and replaces stale runs. `--sample`, `--coverage`
and `--seed` narrow the matrix.

One job from a `hipstr-run-v1` manifest (which the matrix writes) runs alone
with:

```bash
uv run python ../snp_caller_benchmark/scripts/run_hipstr.py \
  --manifest <manifest.yaml> --output-dir <run directory>
```

## The SSR benchmark tables

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_ssr_benchmark_tables.py \
  --run-config config/<ssr benchmark>.yaml
```

(`python -m snp_pipeline.ssr_benchmark` is the same.) Each locus's length
genotype is derived from HipSTR and from every small-variant caller by one
stated rule (`snp_pipeline.ssr_genotypes`, `ssr-length-genotype-v3`: each
copy's length comes from its haplotype, as in the population benchmark's
[SSR length genotypes](population.md#how-a-length-is-read)) and compared with the
truth, across coverages and between tools; the callers' hap.py accuracy is
split by the typed-region stratum each variant falls in. The tables and their
build manifest (`ssr_build_manifest.json`) go to
`<results>/<outputs.directory>/tables/`.

A run that is missing, incomplete or failed stops the build; `--allow-partial`
builds from the runs there are, and the manifest, the tables and the dashboard
say the build is partial. `--bcftools` names the binary.
