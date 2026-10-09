# SSR genotyping with HipSTR, and the SSR benchmark

HipSTR genotypes the SSR loci pop_var_caller's own typing finds, at full
coverage and at each downsampled coverage, so its length genotypes can be
compared locus by locus with those of the small-variant callers and with the
truth. HipSTR is not a SNP caller: it stays out of the caller interface and the
SNP tables.

## Where the loci come from

The loci are the `ssr_locus` rows of `type-regions`, a subcommand of
pop_var_caller's **experimental** second binary, `pop_var_caller_exp`. A plain
`cargo build --release` of the checkout builds it beside the main binary, and
the development container has it at
`/opt/pop_var_caller/target/release/pop_var_caller_exp`. The main binary no
longer has `type-regions`. The build asks the configured binary's `--help` first
and refuses (`HIPSTR_LOCI_CALLER_CLI_UNSUPPORTED`) when it does not list
`type-regions`.

`type-regions` types every base of the regions it is given as one of
`ssr_locus` (one motif, period 1-6: homopolymers included), `ssr_bundle`,
`satellite` or `generic`. Those kinds are the SSR benchmark's strata. It reads
no repeat catalog: it scans the reference FASTA itself. Its `.fai` must already
sit beside the FASTA. The tool would otherwise write one there, and source data
is read-only, so the build refuses (`HIPSTR_LOCI_REFERENCE_INDEX_MISSING`).

Why the binary and every threshold are pinned: `pop_var_caller_exp` is the
caller's experiment binary, kept apart so the production command line does not
grow an experiment's knobs. Its defaults are those knobs, swept and changed
every few weeks. So nothing is left to them.

**Pinned** in the run config, with no default:

- the binary, by `loci.pop_var_caller.binary_sha256`;
- all ten `type-regions` thresholds, each typed when the config is read
  (integers as integers, `min_purity` a number in [0, 1], `min_copies` six
  comma-separated integers with no spaces);
- `loci.window_bp`.

**Refused**, with nothing published:

- a binary whose sha256 is not the pinned one, before anything is typed
  (`TYPE_REGIONS_BINARY_NOT_PINNED`);
- a binary that changed while the build ran: it is hashed again after each
  sample is typed, before that sample's loci are published
  (`TYPE_REGIONS_BINARY_CHANGED_DURING_BUILD`);
- a file whose header states a threshold other than the run config's,
  compared as numbers: the purity as the f32 the tool holds, the copy floors
  one by one (`TYPED_REGIONS_THRESHOLD_MISMATCH`);
- a header that states a knob the build does not pin. A new knob comes with
  its own default (`TYPED_REGIONS_HEADER_KEY_UNKNOWN`);
- a header whose `window_bp` is not the one passed: an echo check, not an
  output comparison (`TYPED_REGIONS_WINDOW_BP_MISMATCH`). The tool documents
  the window as a memory knob that does not change the output;
- a header whose `## tool:` does not end in ` type-regions`
  (`TYPED_REGIONS_TOOL_MISMATCH`). The binary's file name is not checked: a
  versioned copy names itself, and the sha256 pin is what identifies it.

**Recorded** in the loci manifest (`hipstr-loci-v3`):

- the binary's path in the container and on the host, its sha256 measured
  both ways and the pinned one;
- its `--version`, and the commit and dirtiness of the checkout it was built
  from;
- the loci regions' source (`loci_regions`) and the BED's path and sha256;
- every threshold, the window, the header with its tool, and the tool's
  `counts:` summary with every key it prints;
- the reference's sha256, its whole-sequence MD5 and per-contig MD5s. The
  tool's file names no reference digest by design.

`hipstr-loci-v2` manifests, built before over a repeat catalog, are still read
by HipSTR's runs and by the SSR benchmark.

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
  (`hipstr-ssr-genotyping-config-v3`): `results_layout` (the coverage run
  config, relative to this file), the dataset and samples, `loci_regions`
  (the regions the loci are typed over: see below), the full-coverage cell and
  its `alignment_field`, the optional downsampled cells and their
  `alignment_template`, the loci build (`loci.directory`, the container and
  the `pop_var_caller_exp` binary that run `type-regions`, `loci.window_bp`
  and every `type-regions` threshold), HipSTR's image pinned by digest and
  every parameter that can change a genotype, and `outputs.matrix_directory`.
  A `-v2` config still loads for HipSTR runs over loci built under it; the
  loci build refuses it (`HIPSTR_LOCI_CONFIG_OUTDATED`).
- [`config/ssr_benchmark.example.yaml`](../config/ssr_benchmark.example.yaml)
  (`ssr-benchmark-config-v3`): `results_layout`, the dataset and samples,
  `loci_regions`, the truth (`vcf_field`, `confident_bed_field`, a `label`),
  the coverage cells, the tools compared, `loci.directory`, the FILTER values
  that count, and `outputs.directory`.

`loci_regions` names the regions whose loci are typed, genotyped and
benchmarked, in exactly one of two ways:

- `sample_field: <field>`: a per-sample field of the dataset, so each sample
  has its own BED, for example its confident BED;
- `interval: <name>`: a region file of the machine configuration's
  `intervals`, one BED for every sample. This is the same kind of name as the
  coverage run config's `calling_regions`.

`calling_regions` is a bare interval name because it has one kind of source.
`loci_regions` has two, so the key says which: a bare name could be read as
either. Unlike `calling_regions`, `loci_regions` is never left out.

Both run configs must name the same loci regions; the loci manifest pins the
BED's sha256.

From the machine configuration: the dataset's reference (`fasta`, with its
`.fai` beside it), each sample's fields named above (for example
`confident_bed`, `source_alignment`, `truth_vcf`, `noinconsistent_bed`), the
intervals `loci_regions` may name, and the `coverage_alignment` template; the
data root the loci go under and the results root the runs go under; and
`container.pop_var_caller_repo`, the pop_var_caller checkout the development
container mounts. A reference's optional `repeat_catalog` is not read.

## Build the loci

From the study root, on the host, with the development container up (it runs
`pop_var_caller_exp type-regions` there):

```bash
uv run python ../snp_caller_benchmark/scripts/build_hipstr_loci.py \
  --run-config config/<hipstr genotyping>.yaml
```

For each sample, the build:

- types its loci regions and keeps the `ssr_locus` rows;
- converts them to HipSTR's 1-based inclusive region format;
- checks every locus against the BED (a locus that straddles its edge is
  excluded and listed) and against the reference's own bases.

Every other row kind is counted in the loci manifest, with its bases and the
reason it cannot be a HipSTR region.
The outputs, under `<data>/<loci.directory>/<SAMPLE>/`, are published only once
every check passes. The build does not check the BEDs against
`config/intervals.manifest.yaml` (it records each BED's sha256): run
`uv run python -m snp_pipeline.project_config --check` first.

- `--sample` restricts the build; `--force` replaces regions files whose loci
  would change.
- `--pop-var-caller-repo` names the host checkout; by default it is the one
  the container mounts at `/opt/pop_var_caller`, and
  `container.pop_var_caller_repo` and `SNP_PIPELINE_POP_VAR_CALLER_REPO`, if set, must name the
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
stated overlap rule (`snp_pipeline.ssr_genotypes`). It is compared with the
truth, across coverages and between tools. The callers' hap.py accuracy inside
the loci regions is split by the typed-region stratum each variant falls in.
The tables and their build manifest (`ssr_build_manifest.json`) go to
`<results>/<outputs.directory>/tables/`.

The regions the callers called over are not restated in the run config. Each
caller run records its own `intervals_bed` in `run_metadata.json` (the coverage
run config's `calling_regions` decides it: whole autosomes, say), with the
file's size and mtime. Each hap.py run records its `fp_bedfile`, each sample's
confident BED. A recorded path that is relative, or under `/workspace` (a run
inside the development container), resolves against the study root:
`--study-root`, by default the current directory, recorded in the manifest.

Before writing anything, the build refuses unless:

- every caller run's `intervals_bed` is there (`SSR_RUN_REGIONS_MISSING`), and
  is the file the run used: the size and mtime it recorded, and its checksum
  where it recorded one (`SSR_RUN_REGIONS_CHANGED`);
- each sample's loci regions lie inside every caller run's `intervals_bed`
  (`SSR_LOCI_OUTSIDE_CALLING_REGIONS`);
- they lie inside every hap.py run's `fp_bedfile`
  (`SSR_LOCI_OUTSIDE_HAPPY_REGIONS`);
- they lie inside the truth's confident regions
  (`SSR_BED_OUTSIDE_TRUTH_CONFIDENT`).

Each containment refusal counts the bases left outside and names the first
intervals. A BED may be plain or gzip-compressed (`.gz`).

hap.py then decides variants outside the loci regions as well. All of hap.py's
records must still sum to its `summary.csv`
(`SSR_HAPPY_VCF_DISAGREES_WITH_SUMMARY`). The strata describe the loci regions,
so they count only hap.py's records whose REF overlaps them: what
`bcftools view -R` keeps. No summary states those records' totals, so the
strata are not reconciled with one. The strata table of such a build is
`ssr-small-variant-accuracy-by-stratum-v3`, and its sidecar names the loci
regions and the restriction rule. The build manifest is `ssr-build-manifest-v2`,
with each run's calling and hap.py regions and their sha256.

A `ssr-benchmark-config-v2` config is still read. Its `regions_field` is at
once the loci regions, every caller's BED and hap.py's: each run must name that
file, and the strata sum to hap.py's whole summary. It builds the tables, table
versions and sidecars it always built, byte for byte.

Per-draw tables (the region draws of the genome-scale plan) are not built yet.
The INDEL error trace ([indel_error_trace.md](indel_error_trace.md)), which
reads the same loci, stays parked.

A run that is missing, incomplete or failed stops the build; `--allow-partial`
builds from the runs there are, and the manifest, the tables and the dashboard
say the build is partial. `--bcftools` names the binary.
