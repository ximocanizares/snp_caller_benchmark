# SSR genotyping with HipSTR, and the SSR benchmark

HipSTR genotypes the SSR loci pop_var_caller's own typing finds, at full
coverage and at each downsampled coverage, so its length genotypes can be
compared locus by locus with those of the small-variant callers and with the
truth. HipSTR is not a SNP caller: it stays out of the caller interface and the
SNP tables.

## Where the loci come from

The loci are the `ssr_locus` rows of `pvc dev type-regions`, a developer
subcommand of pop_var_caller's binary, `pvc` (under `pvc dev` as of
pop_var_caller 04077a95; top-level at a87ce7b6). A `cargo build --release` of the checkout
builds it, and the development container has it at
`/opt/pop_var_caller/target/release/pvc`. The build asks the configured
binary's `--help` and `dev --help` first and refuses
(`HIPSTR_LOCI_CALLER_CLI_UNSUPPORTED`) when they do not list `dev type-regions`:
an older build (one with a top-level `type-regions` among them), or a retired
binary.

`type-regions` types every base of the regions it is given as one of
`ssr_locus` (one motif, period 1-6: homopolymers included), `ssr_bundle`,
`satellite` or `generic`. Those kinds are the SSR benchmark's strata. It does
not scan the reference: it reads the reference's **tandem-repeat catalog**,
built once by `pvc repeat-catalog`, and types the regions from the repeats the
catalog holds. Which repeats are found at all is the catalog's: its own scan
parameters decided detection, and the three `scan_*` thresholds type-regions
still takes and echoes in its header do not change it.

`type-regions` takes no `--catalog`. It reads `<reference>.repeats.parquet`
beside the reference it is given. The build reads the catalog the machine
configuration names: the reference's `repeat_catalog`, else
`<fasta>.repeats.parquet` beside the FASTA. It hands `type-regions` that
catalog's *reference view*:

- the FASTA itself, when the catalog sits beside it;
- otherwise `<catalog without .repeats.parquet>`, a link to the FASTA, with
  its `.fai` linked beside it. The toolkit's catalog build makes both:
  `uv run python -m snp_pipeline.repeat_catalog --reference <name>`, from
  the study root, which also writes the catalog's build record.

A missing catalog is refused (`POP_VAR_CALLER_CATALOG_MISSING`), and so is a
catalog kept away from the FASTA without its view
(`REPEAT_CATALOG_REFERENCE_VIEW_INVALID`). The reference's `.fai` must already
exist: the tool would otherwise write one, and source data is read-only, so
the build refuses (`HIPSTR_LOCI_REFERENCE_INDEX_MISSING`). With the catalog
beside the FASTA, `type-regions` reads `<fasta>.fai` and nothing else, so an
index declared elsewhere is refused
(`HIPSTR_LOCI_REFERENCE_INDEX_NOT_BESIDE_FASTA`); a view links the declared
index wherever it is. The reference's own digests and the reference check are
read from the FASTA itself, the same bytes as through the view.

Why the binary, the catalog and every threshold are pinned: `type-regions`'
defaults are an experiment's knobs and move, and the catalog decides which
repeats there are to type. So nothing is left to either.

**Pinned** in the run config, with no default:

- the binary, by `loci.pop_var_caller.binary_sha256`;
- the repeat catalog, by `loci.repeat_catalog_sha256` (its build record,
  `<catalog>.build.json`, states it);
- all eleven `type-regions` thresholds (`max_str_bundle_len`, the bundle cap,
  is the eleventh as of 04077a95: a `-v5` config), each typed when the config is read
  (integers as integers, `min_purity` a number in [0, 1], `min_copies` six
  comma-separated integers with no spaces). The three `scan_*` ones are pinned
  and compared like the others, so the header is checked whole, though the
  catalog's pin is what fixes detection. `flank_bp` must be 15
  (`TYPE_REGIONS_FLANK_FIXED`): type-regions reads every tract from the
  catalog with the catalog's fixed 15 bp flank floor (pvc
  `src/repeat_catalog/criteria.rs`, `CATALOG_MIN_FLANK_BP`) whatever
  `--flank-bp` says; `--flank-bp` moves only the bundle radius (how close two
  tracts must be to be typed as one `ssr_bundle`), so another value would be
  recorded as a flank floor that was not applied. The loci manifest says so
  (`type_regions.flank_bp`).

**Refused**, with nothing published:

- a binary whose sha256 is not the pinned one, before anything is typed
  (`TYPE_REGIONS_BINARY_NOT_PINNED`);
- a catalog whose sha256 is not the pinned one, before anything is typed
  (`TYPE_REGIONS_CATALOG_NOT_PINNED`);
- a binary or a catalog that changed while the build ran: each is hashed
  again after each sample is typed, before that sample's loci are published
  (`TYPE_REGIONS_BINARY_CHANGED_DURING_BUILD`,
  `TYPE_REGIONS_CATALOG_CHANGED_DURING_BUILD`);
- a file whose header states a threshold other than the run config's,
  compared as numbers: the purity as the f32 the tool holds, the copy floors
  one by one (`TYPED_REGIONS_THRESHOLD_MISMATCH`);
- a header that states a knob the build does not pin. A new knob comes with
  its own default (`TYPED_REGIONS_HEADER_KEY_UNKNOWN`). A `window_bp`, which
  only the retired experimental binary wrote, is one;
- a header whose `## tool:` does not end in ` dev type-regions` (so a file a
  build before 04077a95 wrote, `pvc type-regions`, is refused too)
  (`TYPED_REGIONS_TOOL_MISMATCH`). The binary's file name is not checked: the
  sha256 pin is what identifies it.

**Recorded** in the loci manifest (`hipstr-loci-v5`; `-v4` manifests, typed
before 04077a95 without `max_str_bundle_len`, are still read):

- the binary's path in the container and on the host, its sha256 measured
  both ways and the pinned one;
- its `--version`, and the commit and dirtiness of the checkout it was built
  from;
- the repeat catalog (`provenance.repeat_catalog`): its path, size, sha256
  and pin, a summary of its build record (the binary that built it, and
  whether the record describes this file), and the reference view
  `type-regions` was handed;
- the loci regions' source (`loci_regions`) and the BED's path and sha256;
- every threshold, the header with its tool, and the tool's `counts:` summary
  with every key it prints;
- the reference's sha256, its whole-sequence MD5 and per-contig MD5s. The
  tool's file names no reference digest and no catalog by design.

Loci manifests built before are still read by HipSTR's runs and by the SSR
benchmark: `hipstr-loci-v3` (the retired experimental binary, which scanned the
FASTA itself in windows and recorded its `window_bp`) and `hipstr-loci-v2` (the
main binary's catalog-based build of its time).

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
  (`hipstr-ssr-genotyping-config-v5`): `results_layout` (the coverage run
  config, relative to this file), the dataset and samples, `loci_regions`
  (the regions the loci are typed over: see below), the full-coverage cell and
  its `alignment_field`, the optional downsampled cells and their
  `alignment_template`, the loci build (`loci.directory`, the container and
  the `pvc` binary that run `type-regions`, `loci.repeat_catalog_sha256` and
  every `type-regions` threshold), HipSTR's image pinned by digest and every
  parameter that can change a genotype, and `outputs.matrix_directory`. A
  `-v4`, `-v3` or `-v2` config still loads for HipSTR runs over loci built
  under it; the loci build refuses it (`HIPSTR_LOCI_CONFIG_OUTDATED`), naming
  the keys to change: `-v4` (pvc `type-regions` before 04077a95) has no
  `loci.type_regions.max_str_bundle_len`; `-v3` had `loci.window_bp` and no
  catalog pin.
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

From the machine configuration: the dataset's reference (`fasta`, its `.fai`,
and its `repeat_catalog`, else the catalog beside the FASTA), each sample's fields named above (for example
`confident_bed`, `source_alignment`, `truth_vcf`, `noinconsistent_bed`), the
intervals `loci_regions` may name, and the `coverage_alignment` template; the
data root the loci go under and the results root the runs go under; and
`container.pop_var_caller_repo`, the pop_var_caller checkout the development
container mounts.

## Build the loci

Build the reference's repeat catalog first, once (it is reused while its build
record matches it), and pin its sha256 in the run config. Then, from the study
root, on the host, with the development container up (it runs
`pvc dev type-regions` there):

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
