# Caller repeatability

Each caller runs three times on the same input, and the replicates are
compared: does a caller give the same calls when nothing changes?

## Inputs

What is run is the study's run config, made from the toolkit's
[`config/repeatability.example.yaml`](../config/repeatability.example.yaml)
(`repeatability-config-v1`): the machine-configuration dataset, its samples,
the callers, the one coverage and seed, `reference_build`, `resources`, and
each caller's manifest `params` and `caller_args`. Nothing has a default. The
samples are any the dataset declares, and the callers any the common caller
interface runs (a caller it does not run is refused).

Where the inputs are comes from the machine configuration:

| Key | Used for |
| --- | --- |
| `datasets.<dataset>.reference` -> `references.<name>.fasta`, `fai` | every caller |
| `datasets.<dataset>.samples.<sample>.confident_bed` | the regions called, and the confident regions |
| `datasets.<dataset>.samples.<sample>.truth_vcf` (with `.tbi`) | required by the manifests |
| `datasets.<dataset>.templates.coverage_alignment` | the one shared alignment per sample, `{sample}`, `{label}` (e.g. `30x`), `{seed}` |
| `datasets.<dataset>.samples.<sample>.source_alignment` | what that alignment is drawn from, over the `confident_bed`, when it is missing |

The run config is checked against the machine configuration -- every sample
in the dataset with both fields -- before the container is asked anything or a
file is written.

Repeatability always calls, and draws a missing alignment, over each sample's
`confident_bed`: it does not follow a coverage benchmark run config's
`calling_regions`
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#inputs)), yet it
shares the `coverage_alignment` path with the coverage runner, which refuses
to reuse an alignment drawn over other regions than the ones it calls over.

## Run

From the study root, on the host, with the development container up and
mounting the study; freebayes, gatk and pop_var_caller run inside the
container, deepvariant on the host:

```bash
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" \
  ../snp_caller_benchmark/scripts/run_repeatability.sh --config config/<repeatability>.yaml
```

Each sample is downsampled once, and that exact alignment is reused by all
three replicates of all callers. Without `SNP_PIPELINE_WORKSPACE_ROOT` the
launcher takes the toolkit as the workspace, and would read its configuration
and write its results there.

- `--sample` and `--caller` narrow the run config; they cannot add to it.
  `experiment.json` then records the narrowed samples and callers, and the
  tables below tabulate exactly those.
- `--manifests-only` runs no caller, but writes the manifests,
  `experiment.json` and its provenance, and still draws any missing shared
  alignment; with `--no-prepare-alignments` as well, a missing alignment is
  refused (`REPEATABILITY_ALIGNMENT_MISSING`).
- A missing shared alignment is drawn by `snp_pipeline.coverage_single_pass`
  ([input_preparation.md](input_preparation.md#downsampled-alignments-one-pass-per-sample-and-seed)),
  the toolkit's one way of drawing them, in the container, as a `.cram` (the
  `coverage_alignment` template must name one), over the sample's
  `confident_bed`, with the same checks before anything runs as the coverage
  runner's. How it runs comes from the run config's optional
  `alignment_preparation` block (`decode_threads`, `encode_threads`,
  `memory_gb_per_output`, `output_bytes_per_base_per_x`), which the
  `--alignment-*` flags override key by key; with neither, drawing is refused
  (`COVERAGE_ALIGNMENT_PREPARATION_MISSING`).
- `--machine-config` names the machine configuration; `--output-root`
  overrides where the experiment goes; `--no-prepare-alignments`,
  `--container-name`, `--container-python` and `--force` are the rest
  (`python -m snp_pipeline.repeatability_runner --help`).

The experiment goes under `<results>/repeatability/<coverage>x.seed<seed>/`:
`manifests/<sample>/<caller>/replicate_<n>.yaml`,
`runs/<sample>/<caller>/replicate_<n>/` (a caller bundle each, run id
`repeatability_<coverage>x_<sample lowercase>_<caller>_r<n>`),
`experiment.json` (coverage, seed, samples, callers) and
`experiment.provenance.json` (the run config's path and sha256, the dataset,
the machine).

## Tables

After the runs finish:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_repeatability_tables.py \
  --runs-dir results/repeatability/<coverage>x.seed<seed>/runs \
  --output-dir results/repeatability/<coverage>x.seed<seed>/tables
```

`--config config/<repeatability>.yaml` can stand in for `--runs-dir` (the
runs are then `<results>/repeatability/<coverage>x.seed<seed>/runs` on this
machine), and `--output-dir` defaults to `tables/` beside the runs. Every row
carries the coverage of the runner's `experiment.json` beside the runs (the
rows have no seed column; the seed is recorded in the dashboard tables'
sidecars); a `--coverage` that contradicts it is refused. The builder reads
the samples and callers `experiment.json` records -- whichever they are, of a
GIAB trio or not, callers this toolkit lists or not -- three replicates each,
and refuses with the count of missing VCFs if any is absent. An
`experiment.json` without a non-empty list of distinct `samples` and
`callers` is refused (`REPEATABILITY_EXPERIMENT_METADATA_INVALID`), and so is
a `--min-qual CALLER=VALUE` naming a caller it does not record
(`REPEATABILITY_MIN_QUAL_CALLER_UNKNOWN`).

A replicate's VCF that writes an allele more than once is read under the
toolkit's rule for caller VCFs
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#alleles-written-more-than-once)):
the first record of the allele in file order -- a call or not -- and none of
the others. It used to be refused when two of its records carried the ALT.
Each such VCF gets a `WARNING [DUPLICATE_ALLELES_DROPPED]` line on stderr,
and the dashboard tables' sidecar records each such VCF -- its sample,
caller, replicate and path -- with its count under
`run.duplicate_alleles_dropped` (none when nothing was dropped).

It writes `repeatability.tsv`, `repeatability_pairs.tsv` and
`repeatability_variants.tsv` at the requested thresholds (`--filter-mode`,
`--min-qual`) and, unless `--no-dashboard-tables` is given, the four tables
the dashboard reads:

- `repeatability_summary_sweep.tsv` and `repeatability_pairs_sweep.tsv`, at
  every QUAL threshold on a bounded grid and in both `FILTER` modes;
- `repeatability_variant_detail.parquet`, one row per allele;
- `repeatability_qual_histogram.tsv`.

Each carries a `.metadata.json` sidecar recording the grid it was built on, so
tables from two runs cannot be joined by accident. `--qual-sweep-points` sizes
that grid (default 200); a smaller value trades resolution in the QUAL control
for smaller tables.

`repeatability_variants.tsv` is deprecated. Every row of it is derivable from
`repeatability_variant_detail.parquet`, which also carries each replicate's
`FILTER` and so answers both filter modes, at about a tenth of the size
(7.54 MB against 0.70 MB on the run the module documents). Stop reading it;
it will stop being written.

## Dashboard

```bash
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/run_repeatability_dashboard.sh
```

The page, on port 2721, selects the experiment's coverage and seed, the
sample and the VCF `FILTER` mode, with an independent minimum QUAL per caller.
It reads the tables above under `<results>/repeatability` (the page takes
another root from `GIAB_REPEATABILITY_ROOT`, which the launcher passes on;
see [dashboards.md](dashboards.md#where-each-page-reads)) and
opens no VCF, so a threshold selects a
precomputed row rather than re-deriving SNP/INDEL Jaccard, genotype
concordance and 1/3, 2/3 or 3/3 variant presence. Without the tables it says
which are missing and prints the command, and draws nothing.

The QUAL control moves along the grid, not freely. Because the grid is drawn
at ranks of the alleles it is finest where the alleles are and coarse only in
the sparse high-QUAL tail. An experiment with no
`experiment.json` is labelled 30x seed 42 by the page's fallback, and offers
no sample.
