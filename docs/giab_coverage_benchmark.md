# GIAB coverage benchmark

Truth-based accuracy of each caller, per sample, at full coverage and at a
matrix of downsampled coverages and seeds: call every cell, run hap.py over
it, and build the canonical tables the trio dashboards read.

## Order of the steps

1. Inputs: the reference, each sample's full-coverage alignment, confident BED
   and truth VCF, declared in the machine configuration; the downsampled
   alignments ([input_preparation.md](input_preparation.md#coverage-subsamples)).
2. Call the downsampled matrix and the full-coverage arm, each run a managed
   run ([callers.md](callers.md)): one per cell, and one per sample and caller
   of its full-coverage alignment, in one sitting of
   `run_coverage_robustness_callers.py --arms downsampled,full` (below).
3. Run hap.py and rebuild the tables (`run_coverage_benchmarks.py`).
4. Optionally: the false-negative SNP list, the run manifest and the runtime
   table.
5. Mendelian consistency ([mendelian.md](mendelian.md)), then the trio summary
   tables ([trio_summary.md](trio_summary.md)), then the dashboards
   ([dashboards.md](dashboards.md)).

## Inputs

From the machine configuration (`config/machine.local.yaml`):

| Key | Used for |
| --- | --- |
| `datasets.<dataset>.reference` | the reference name below |
| `references.<name>.fasta` (and `fai`) | every caller and hap.py |
| `references.<name>.vcfeval_sdf` | hap.py's vcfeval engine; built on the first hap.py run if missing |
| `datasets.<dataset>.samples.<sample>.confident_bed`, or the field the run config's `regions.confident_field` names (v2) | the sample's **confident BED**: the regions hap.py evaluates in (`-f`), and the regions called unless the run config names calling regions (`regions.calling` in v2, `calling_regions` in v1) |
| `datasets.<dataset>.samples.<sample>.truth_vcf` | the truth hap.py compares with, and the quality builder reads genotypes from one contig at a time (bgzipped and tabix-indexed: the builder refuses a multi-contig truth without its `.tbi` or `.csi`) |
| `datasets.<dataset>.templates.coverage_alignment` | the downsampled alignment of `{sample}`, `{label}` (e.g. `30x`) and `{seed}` |
| `intervals.<name>` | a pinned BED; `run_coverage_benchmarks.py` checks a sample's confident BED that an interval names against `config/intervals.manifest.yaml` before any hap.py work, and `run_coverage_robustness_callers.py` checks the interval the run config's calling regions name before anything is written, for either arm it calls |
| `stratification_sources.<name>.index` (and optional `.reference`) | a release of stratification BEDs, by its hap.py-format index, that the run config's stratification set (`regions.stratification` in v2, `stratification_set` in v1) selects strata from ([input_preparation.md](input_preparation.md#stratification-sets)) |

From the study's run config, made from the toolkit's
[`config/coverage_benchmark.example.yaml`](../config/coverage_benchmark.example.yaml)
(`coverage-benchmark-config-v2`; `coverage-benchmark-config-v1` is still read,
[below](#run-config-schemas-v1-and-v2)): the dataset, samples, callers, the
`region_stratum` label, the downsampled coverages and seeds, the
full-coverage arm's layout (`full_coverage`: its nominal coverage and seed,
`run_directory`, `query_cache_directory`, and `run_id`; optional, below),
and the outputs (`tables_directory`, under the results root, and `matrix`,
beside the run config). The trio dashboards read `<results>/trio_benchmark/tables/`, so a
study whose tables they should show sets `tables_directory:
trio_benchmark/tables`.

The samples are any the machine's dataset declares -- HG001, the Han Chinese
trio HG005-HG007, as well as the Ashkenazi trio -- and the callers any whose
runs are there: the tables put the callers the toolkit knows first, in its
order, and any other after them by name. Seven keys are optional:

- `trio` (`child`, `father`, `mother`) says whose child and parents the
  samples are, and so the `family_role` of every accuracy row; a sample
  outside it carries `none`. Left out, it is the GIAB Ashkenazi trio
  (HG002, son of HG003 and HG004).
- `caller_settings` gives each caller's manifest `params` and `caller_args`,
  and optionally its `resources` (`threads` and `memory_gb`, both), for
  `run_coverage_robustness_callers.py` (below); `run_coverage_benchmarks.py`
  does not read it.
- `alignment_preparation` (`decode_threads`, `encode_threads`,
  `memory_gb_per_output`, `output_bytes_per_base_per_x`, all four) says how
  `run_coverage_robustness_callers.py` draws missing alignments (below); its
  flags override it, and without either it draws none.
- the calling regions (`regions.calling` in v2, `calling_regions` in v1)
  name an interval of the machine configuration's
  `intervals` -- whole autosomes, say, written with `build_contig_bed.py`
  ([input_preparation.md](input_preparation.md#a-calling-bed-of-whole-contigs))
  -- that every sample is called over by `run_coverage_robustness_callers.py`
  (below). Left out, each sample is called over its own confident BED. It
  applies to the runs that runner writes, the downsampled cells and, with
  `--arms full`, the full-coverage arm (below); a full-coverage arm called
  otherwise must be called over the same interval for the two arms to be
  comparable. Both runners refuse, when resolving the run
  config, an interval the machine does not declare
  (`COVERAGE_BENCHMARK_CALLING_REGIONS_UNKNOWN`) or whose file is absent
  (`COVERAGE_BENCHMARK_CALLING_REGIONS_MISSING`; the runners' up-front check
  of the machine's inputs, `MACHINE_CONFIG_INPUT_MISSING`, usually says so
  first), and one that leaves any sample's confident base outside it, naming
  the uncovered bases (`COVERAGE_BENCHMARK_CALLING_REGIONS_UNCOVERED`): hap.py
  would count those bases as false negatives. hap.py and the tier-1 tables do
  not otherwise read it: `run_coverage_benchmarks.py` always evaluates each
  sample inside its confident BED. Tier 2 reads the detail draws inside it
  ([below](#detail-draws-tier-2)).
- the stratification set (`regions.stratification` in v2, `stratification_set` in v1) names a
  stratification set file, relative to the run config: every hap.py run then
  gets its sample's strata, and the runner writes `accuracy_by_stratum.tsv`
  ([below](#per-stratum-accuracy)). Left out (or `null`), hap.py runs without
  strata and nothing else changes.
- `duplicate_allele_classes` labels, per caller, the records of an allele its
  VCF writes more than once in the duplicate-allele report, by an INFO key; and
  `derived_callers` declares pseudo-callers that keep one record of each
  such allele by a rule of their own, which hap.py and every table then
  measure beside the callers. Both are read in v1 and v2 alike, and neither
  changes what a run config without it means
  ([below](#alleles-written-more-than-once)).

### Run config schemas: v1 and v2

`coverage-benchmark-config-v2` gathers the regions of the two tiers in one
block, and has no top-level `stratification_set` or `calling_regions`
(refused, so each is named in one place only):

```yaml
regions:
  confident_field: confident_bed      # required: the machine dataset's per-sample field
  calling: <interval>                 # optional: an interval of the machine
  detail: region_draws/<set>.yaml     # optional: a draw set, relative to the run config
  detail_stratum: <label>             # with detail, and only with it
  detail_census: false                # optional, with detail only: count the census too
  detail_bootstrap: {replicates: 1000, confidence_level: 0.95, seed: 0}  # optional, with detail
  stratification: stratifications/<set>.yaml   # optional
```

One rule names the keys: a key ending in `_field` names a per-sample field of
the machine's dataset (each sample has its own file); any other names one
thing for every sample -- an interval of the machine (`calling`), a file
relative to the run config (`detail`, `stratification`) -- or a label
(`detail_stratum`).

- `confident_field` names the per-sample field of the machine's dataset that
  hap.py evaluates inside (`-f`): tier 1. A sample without it is refused
  (`MACHINE_CONFIG_SAMPLE_FIELD_MISSING`, naming the field).
- `calling` is v1's `calling_regions` ([above](#inputs)), its refusals naming
  `regions.calling`.
- `detail` names a draw set of detail regions
  ([input_preparation.md](input_preparation.md#sampling-detail-regions)), a
  `.yaml` file relative to the run config: tier 2
  ([below](#detail-draws-tier-2)). `detail_stratum` is the `region_stratum`
  its tables carry; it is required with `detail`, refused without it, and
  refused when it is the tier-1 `region_stratum`.
- `detail_census` (`true` or `false`, the default) adds the draw set's
  census pseudo-draw to tier 2, and `detail_bootstrap` sets the bootstrap of
  the tier-2 estimates: `replicates` (at least 100; default 1,000),
  `confidence_level` (in (0, 1); 0.95) and `seed` (0 to 2^32 − 1; 0), each
  optional ([below](#weighted-estimates-and-their-intervals)). Both are
  refused without `detail`.
- `stratification` is v1's `stratification_set`.
- `outputs.quality_storage` defaults to `parquet` in v2 (`tsv` in v1): a run
  config that must reproduce TSV bytes says `tsv`.

A v1 run config is read as before and means the v2 one with
`confident_field: confident_bed`, no `detail`, its `calling_regions` as
`calling`, its `stratification_set` as `stratification` and
`quality_storage: tsv` unless it says otherwise: its plan, commands, tables
and sidecars do not change.

**Moving a run config from v1 to v2.** Set `schema_version:
coverage-benchmark-config-v2`; move `calling_regions` to `regions.calling`
and `stratification_set` to `regions.stratification`; add
`regions.confident_field: confident_bed`; and **write
`outputs.quality_storage`**: `tsv` to keep a tables directory a v1 run config
wrote (v1's default), or `parquet` to switch it deliberately. A v2 run config
that leaves the key out means `parquet`, and one aimed at a tables directory
that holds `quality.tsv` is refused before any work by any sitting that builds
the quality table (`QUALITY_STORAGE_IMPLICIT_SWITCH_REFUSED`): the switch
would delete that table and every TSV fragment and rebuild them all.

## Calling the downsampled matrix

`run_coverage_robustness_callers.py` calls the downsampled matrix of the same
run config `run_coverage_benchmarks.py` measures: one manifest per sample,
caller, downsampled coverage and seed under
`<results>/coverage_<label>.seed<seed>/manifests/<sample>/<caller>.yaml`, each
run through its wrapper into
`<results>/coverage_<label>.seed<seed>/<caller>/<sample>/`. Run it on the host
from the study root, with the development container up:

```bash
uv run python ../snp_caller_benchmark/scripts/run_coverage_robustness_callers.py \
  --config config/<coverage benchmark>.yaml \
  --no-prepare-alignments --skip-existing-success
```

- `--config` is the run config, and required: its `dataset` (the machine
  configuration's dataset whose `coverage_alignment` template and samples it
  reads), `samples`, `callers`, and `downsampled` coverages and seeds are the
  matrix. A run config with no downsampled arm has nothing to call
  (`COVERAGE_ROBUSTNESS_NO_DOWNSAMPLED_ARM`). `--machine-config` names the
  machine configuration (default `config/machine.local.yaml`); a machine
  configuration given as `--config` is refused, naming the right flag.
- Each manifest's `inputs.intervals_bed`, the regions called, is the
  interval the run config's calling regions name, or, without them, the
  sample's confident BED; `inputs.confident_bed` is always the sample's
  confident BED (the `regions.confident_field` of a v2 run config). With
  calling regions, before an alignment is built or a manifest written:
  - the run needs the study's `config/intervals.manifest.yaml` in its working
    directory (`INTERVAL_MANIFEST_MISSING` without it); when it pins the
    interval, a file whose checksum or extent changed is refused
    (`INTERVAL_CHECKSUM_MISMATCH`, `INTERVAL_EXTENT_MISMATCH`), and the run
    prints `PINNED`, or `NOTE` when the manifest has no entry for it;
  - every existing alignment of the selection must have been drawn over the
    interval, as its coverage record (`<name>.coverage.json` beside a
    `<name>.cram`, `<name>.bam.coverage.json` beside a `<name>.bam`) says in
    `regions_bed`. One without a record, or drawn over another BED -- a
    regional CRAM holding only the reads inside the confident BED, say -- is
    refused (`COVERAGE_ROBUSTNESS_ALIGNMENT_REGIONS_MISMATCH`), also under
    `--no-prepare-alignments`: point `coverage_alignment` at a new location,
    or pass `--force-alignments` to draw them again.
- Each caller's manifest `params` and `caller_args` come from the run
  config's `caller_settings`, copied as written. Its `resources` are the
  caller's `resources` there, when given, and otherwise `--threads` (default 4)
  threads and 16 GB; `{threads}` in an argument becomes those threads. A
  caller's resources are what each of its runs reserves from the study's
  caller budget ([callers.md](callers.md#caller-slots)): give a
  single-threaded caller one thread and DeepVariant its shards, and as many
  runs as fit go at once. Without `resources` the manifests are byte for byte
  what they were before the key existed. Giving or changing a caller's
  `resources` changes its manifests, which the execution fingerprint covers:
  cells that already succeeded are then reused only through
  `--skip-existing-success` (or the sweep executor's `--resume`), and run again
  otherwise. A run config without the block
  gets the runner's defaults: freebayes with `--min-alternate-count=2`,
  deepvariant with `model_type: WGS`, `emit_gvcf: true` and
  `--num_shards={threads}`, gatk and pop_var_caller with none (pop_var_caller
  then calls with pvc's compiled-in defaults, which every manifest states as
  `params.parameters: defaults`; `fit` -- about 40-60 h a whole-genome run --
  or a parameters file must be configured, [callers.md](callers.md#pop_var_caller)).
  Each run's `run_metadata.json` records the source it called with
  (`caller_parameters`); the coverage tables do not carry it yet.
  pop_var_caller's manifests name the reference's repeat catalog, and the
  runner refuses a matrix with pop_var_caller before writing anything when the
  catalog is not built (`POP_VAR_CALLER_CATALOG_MISSING`). A caller the
  common caller interface does not run is refused
  (`COVERAGE_ROBUSTNESS_CALLER_UNSUPPORTED`; leave it out with `--caller`),
  and one it runs that has no default needs `caller_settings`
  (`COVERAGE_ROBUSTNESS_CALLER_SETTINGS_MISSING`).
- `--sample`, `--caller`, `--coverage` and `--seed` (each repeatable) narrow the
  run config's matrix and never reach beyond it: a value it does not list is
  refused before anything is written (`COVERAGE_ROBUSTNESS_SELECTION_INVALID`).
- `--manifests-only` writes the manifests and runs no caller, but still tries
  to build every missing alignment unless `--no-prepare-alignments` is given
  too; `--skip-existing-success` skips a cell whose `exit_status.json` says
  success and whose `run_metadata.json` records the `inputs.intervals_bed` its
  new manifest names (the same file, however spelled), and every other input
  the manifest names -- the alignment and its index above all -- as the same
  file with the size and modification time it has now. A cell that succeeded
  over other regions or other inputs (a source alignment made again, say), or
  that records none, is run again, saying why (`RERUN`), and the wrapper's own
  reuse check decides from there.
- Without `--no-prepare-alignments` it first draws the alignments the cells
  need, through `snp_pipeline.coverage_single_pass`, the toolkit's one way of
  drawing them
  ([input_preparation.md](input_preparation.md#downsampled-alignments-one-pass-per-sample-and-seed)),
  in the container, through `podman exec --workdir /workspace <container>
  <--container-python>`, from the host (or directly, inside the container).
  The cells to draw -- missing, partial (a CRAM without its index counts as
  missing), or every one with `--force-alignments` -- are grouped by sample
  and seed, and each **single-pass group** is drawn in one read of the
  sample's `source_alignment`: only the reads over the regions called, at a
  coverage measured over them (the sample's confident BED, or the
  calling regions' interval -- whole contigs, N gaps included, so the target
  coverage is averaged over all of it), into exactly the files the
  `coverage_alignment` template names. For one seed a lower coverage keeps a
  subset of the reads of a higher one: the 5x of a seed is nested in its 10x,
  and so on. A complete alignment, or one drawn before the single pass
  (foreign), is reused as always (with calling regions, only if drawn over
  them, above).
- Before any group draws, every refusal comes first, each with its code:
  a cell whose v2 record says it was drawn otherwise
  (`COVERAGE_OUTPUT_MISMATCH`, unless `--force-alignments`); a template that is
  not `.cram` (`COVERAGE_OUTPUT_FORMAT_INVALID`); a sample without
  `source_alignment` (`COVERAGE_SOURCE_ALIGNMENT_MISSING`); no
  `alignment_preparation` (`COVERAGE_ALIGNMENT_PREPARATION_MISSING`, below); a
  group beyond the caller budget (`COVERAGE_GROUP_EXCEEDS_BUDGET`); outputs
  whose estimated size does not fit the free space of their filesystem --
  every group counts, since the outputs stay (`COVERAGE_DISK_SPACE_INSUFFICIENT`,
  with the numbers); an output directory, or the source coverage records'
  directory, not writable inside the container (`COVERAGE_OUTPUT_UNWRITABLE`,
  naming the directory and the `container.data_mounts.<name>.writable` entry
  to change); and then, after each sample's source is measured once (or its
  record reused), a target above the source's coverage
  (`TARGET_COVERAGE_UNAVAILABLE`). Each sample's measured source coverage is
  kept under the results root, in
  `coverage_alignments/source_coverage/<sample>.<sha256 of its regions, first
  12>.source_coverage.json`, whatever cells are missing, and reused by its
  seeds and later runs.
- How groups run comes from the run config's `alignment_preparation`
  (`decode_threads`, `encode_threads`, `memory_gb_per_output`,
  `output_bytes_per_base_per_x`); `--alignment-decode-threads`,
  `--alignment-encode-threads`, `--alignment-memory-gb-per-output` and
  `--alignment-output-bytes-per-base-per-x` override it key by key. With
  neither, drawing is refused; nothing is defaulted. A group reserves a caller
  slot, like a caller run, in the process that draws (a `podman exec` forwards
  no signal, and a killed one exits 0): the decode threads plus the encode
  threads per alignment it draws, and the memory per alignment times their
  number. `--no-execution-lock` reserves none. `--jobs N` keeps up to N groups
  (and, first, N measurements) going at once, each one's output appended to
  `<results>/coverage_alignments/logs/<sample>.seed<seed>.launch.log` (or
  `<sample>.source_coverage.launch.log`). Every group is then checked: each of
  its cells must be complete, whatever its exit status said. A failed one does
  not stop the others; with `--jobs 1` the first failure stops the sitting.
  If any failed, no manifest is written, no caller runs and the run exits 1.
  `--alignments-only` draws the alignments and stops, so a study can prepare
  every one before any caller runs:

  ```bash
  uv run python ../snp_caller_benchmark/scripts/run_coverage_robustness_callers.py \
    --config config/<coverage benchmark>.yaml \
    --alignments-only --jobs 2
  ```

- Every manifest's `inputs.reference_build` is the machine configuration's
  `references.<name>.build` of the dataset's reference; a reference without
  one is refused before anything is written
  (`MACHINE_CONFIG_REFERENCE_BUILD_MISSING`).
- `--jobs N` (default 1) keeps up to N cells going at once, submitted in the
  order coverage, seed, sample, caller; each still waits for a caller slot
  that fits the study's budget, so N is only how many wait at a time. With
  `--jobs 1` the cells run one after another, their wrapper output on the
  terminal, and the run stops at the first failed cell. With more, each
  cell's wrapper output is appended to its launch log,
  `<results>/coverage_<label>.seed<seed>/logs/<sample>/<caller>.launch.log`
  (the bundle's own `stdout.log` and `stderr.log` are unchanged); the terminal
  gets `RUN`, `SKIP`, `RERUN`, then `DONE` or `FAILED` per cell; a failed
  cell does not stop the others; and a closing summary counts the cells that
  succeeded, were skipped and failed, names each failed cell with its output
  directory and log, and the run exits 1 if any failed. Whatever goes wrong
  with one cell -- its record cannot be read, its log cannot be opened, its
  wrapper cannot start (`FAILED ... could not start`) -- is that cell's
  failure; the summary is printed however the sitting ends, Ctrl-C included.
- `--no-execution-lock` writes `runtime.execution_lock: false` into every
  manifest: the runs reserve no caller slot and run beside everything,
  whatever the budget.
- For a long matrix, the manifests can also be written with
  `--manifests-only --no-prepare-alignments` and run with the toolkit's sweep
  executor, which resumes, carries on past a failure and waits for a live run
  of a failed cell before clearing it
  ([caller_sweeps.md](caller_sweeps.md)); the reference study's
  `scripts/run_coverage_sweep.sh` is a launcher for it.

The full-coverage arm is one managed run per sample and caller into
`<results>/<run_directory>/<caller>/<sample>/`, `<run_directory>` as the run
config's `full_coverage.run_directory` names it (with `{sample}` or
`{sample_lower}`, one directory per sample). The same runner calls it with
`--arms full`, or both arms in one sitting with `--arms downsampled,full`
(the default is `downsampled` alone):

```bash
uv run python ../snp_caller_benchmark/scripts/run_coverage_robustness_callers.py \
  --config config/<coverage benchmark>.yaml \
  --arms downsampled,full --jobs 48 --skip-existing-success
```

- Each run calls the sample's `source_alignment` as it is, with the index
  found beside it by its format (a CRAM's `.crai`; a BAM's `.bai` or `.csi`,
  appended or replacing the suffix), which its manifest's `reads_bam_bai`
  names; with the matrix's caller settings and resources, over the same
  calling regions (the run config's, or the sample's confident BED), inside
  the same caller slots. Its manifest is
  `<run_directory>/manifests/<sample>/<caller>.yaml`, its launch log
  `<run_directory>/logs/<sample>/<caller>.launch.log`, and its run id the one
  the results layout files it by, the run directory's name (`<run_directory>`
  with its `{sample}` filled in; `_no_dust_no_baq` appended for that pvc
  variant), which the caller-version comparison checks its bundle against;
  the terminal names it `<caller> <sample> <full>x seed<seed> (full
  coverage)`. `--skip-existing-success` skips it as it skips a cell.
- Its runs are submitted before the matrix's. The caller slots admit waiting
  runs in no particular order, so the order matters only with fewer `--jobs`
  than runs: then the full-coverage runs are the first to wait for a slot.
- `--coverage` and `--seed` narrow the downsampled arm only; given with
  `--arms full` they are refused (`COVERAGE_ROBUSTNESS_SELECTION_INVALID`).
  `--alignments-only` with `--arms full` is a usage error (the runner stops,
  naming it, before reading anything): it draws the downsampled arm's
  alignments, and there are none to draw.
- Refused before anything is written: a run config without a
  `full_coverage` block (`COVERAGE_ROBUSTNESS_NO_FULL_COVERAGE_ARM`); a sample
  without `source_alignment` (`COVERAGE_SOURCE_ALIGNMENT_MISSING`), or whose
  alignment or index is missing (`COVERAGE_ROBUSTNESS_SOURCE_ALIGNMENT_UNREADY`).
- In either arm, when the selection runs pop_var_caller, an alignment whose
  header (read with `samtools view -H` on the host) does not say `@HD
  SO:coordinate`, or carries an `@SQ` `M5` that is not 32 hexadecimal digits,
  is refused before anything is written
  (`COVERAGE_ROBUSTNESS_ALIGNMENT_HEADER_INVALID`): pvc refuses it. An `@SQ`
  without `M5` is ordinary input to pvc. Checked: every `source_alignment` the
  full-coverage arm calls, and every downsampled alignment that exists and
  would be reused (one drawn elsewhere need not be sorted; one
  `--force-alignments` draws again is not checked). `build_region_cram.py`
  makes a coordinate-sorted copy of a source alignment
  ([input_preparation.md](input_preparation.md#whole-contigs-or-a-beds-regions-of-one-alignment-as-a-header-fixed-cram)).
- A run of either arm that failed leaves a directory its wrapper will not
  reuse (`EXISTING_RUN_NOT_REUSABLE`, kept out of `exit_status.json`, which
  still says the earlier failure): `--force` replaces it, and with
  `--skip-existing-success` only what did not succeed runs again.

## hap.py and the tables

Run on the host from the study root (hap.py runs under podman, from
`docker.io/jmcdani20/hap.py:v0.3.12`):

```bash
uv run python ../snp_caller_benchmark/scripts/run_coverage_benchmarks.py \
  --config config/<coverage benchmark>.yaml
```

For every sample, caller and cell it runs hap.py against the sample's truth
inside its confident BED (outputs under the cell's `benchmark/` directory),
then rebuilds every table from all of them:

| Table (in `outputs.tables_directory`) | Content |
| --- | --- |
| `accuracy.tsv` | hap.py's `ALL` and `PASS` rows, per caller, sample, cell and variant type; genotype concordance as `QUERY.TP / (QUERY.TP + FP.gt)` |
| `quality.tsv` | each PASS (or unfiltered) call inside the confident BED, with its exact normalized-allele TP/FP status and its QUAL; with `outputs.quality_storage: parquet`, the Parquet dataset `quality/` (one directory per caller and sample) instead ([below](#keeping-the-quality-table-as-parquet)) |
| `qual_histograms.tsv`, `qual_threshold_sweeps.tsv` | QUAL distributions and threshold sweeps |
| `genotype_quality_summary.tsv`, `genotype_quality_histograms.tsv` | GQ and DP summaries |
| `caller_overlap.tsv` | calls shared between callers |
| `coverage_benchmark_run_history.tsv`, `coverage_benchmark_run_summary.json` | what each invocation did |
| `accuracy_by_stratum.tsv` | only with a stratification set (`regions.stratification`, or v1's `stratification_set`): hap.py's `ALL` and `PASS` rows per stratum, from its `extended.csv` ([below](#per-stratum-accuracy)) |
| `run_resources.tsv` | what each selected run cost -- wall time, peak RSS, mean CPU, CPU hours, declared threads, concurrent jobs, host, stages and parameter source -- from its `run_metadata.json`, or the `run_resources.json` of a run made by hand; rewritten on every sitting, `--skip-accuracy` too ([below](#run-resources)) |
| `duplicate_allele_sites.tsv` (or `.parquet`, as `outputs.quality_storage` says), `duplicate_allele_summary.tsv` | every record of every allele a run's VCF writes more than once, with its class, genotype, the truth's and whether it is right; and their counts per run and class ([below](#alleles-written-more-than-once)) |
| `detail/<draw set>/accuracy_detail.tsv`, `detail/<draw set>/accuracy_cells/`, `detail/<draw set>/quality/`, `detail/<draw set>/regions/` | only with a v2 `regions.detail`: hap.py's counts, per cell and summed, the quality rows and the regions of each detail draw ([below](#detail-draws-tier-2)) |
| `detail/<draw set>/accuracy_detail_estimates.tsv`, `detail/<draw set>/detail_draw_spread.tsv` | with `regions.detail`: each draw's weighted estimates with bootstrap intervals, and their spread across the draws ([below](#weighted-estimates-and-their-intervals)) |
| `detail/<draw set>/accuracy_detail_census.tsv`, `detail/<draw set>/census_cells/`, `detail/<draw set>/census_regions.parquet` | with `regions.detail_census: true`: the census pseudo-draw, every cell of the frame, summed, per cell, and its cells ([below](#the-census-pseudo-draw)) |

Each table but the run history and run summary has a `.metadata.json`
sidecar. The benchmark matrix
(`config/benchmark_matrix.example.yaml` format) goes to the run config's
`outputs.matrix`.

Options worth knowing:

- `--sample`, `--caller`, `--coverage`, `--seed` restrict the run to part of
  the run config (never beyond it). **A restricted run rebuilds the tables and
  the matrix from its selection alone and replaces the full ones**: follow it
  with a full `--skip-happy` run, which reuses every hap.py output and
  rebuilds the tables over the whole run config.
- `--skip-happy` reuses every hap.py summary and cache and only rebuilds the
  tables; `--force` reruns hap.py (with a detail set, only narrowed by a
  selection or with `--skip-happy`: `HAPPY_FORCE_WITH_DETAIL_REFUSED`,
  [below](#detail-draws-tier-2));
  `--skip-accuracy`, `--skip-quality`, `--force-accuracy`, `--force-quality`
  and `--force-analysis-cache` do the same per table family, tier 2 included;
  `--skip-detail` leaves the tier-2 tables as they are.
- `--sdf-dir` names the vcfeval SDF, overriding the machine configuration's
  `references.<name>.vcfeval_sdf`; `--skip-sdf` and `--force-sdf` control
  building it.
- `--jobs` and `--threads-per-job` set the parallel hap.py jobs.
  `--max-total-threads`, `--memory-per-job-gb` and `--max-memory-gb` declare a
  budget, and a request exceeding it is refused; no memory limit is applied to
  the jobs.
- `--quality-jobs` (default: `--jobs`) is how many worker processes the
  quality builder runs ([below](#how-the-quality-tables-are-built)). Each is
  counted as 2 threads (Python and the bcftools or tabix it reads) and 1 GB
  (about twice the 0.5 GB measured over a whole-genome cell of four runs)
  against `--max-total-threads` and `--max-memory-gb`, apart from hap.py's
  jobs, which run before it; a request beyond the budget is refused. With
  `regions.detail_census: true` the same workers count the census, each
  counted as 1.5 GB ([below](#the-census-pseudo-draw)). The run
  summary records it under `quality_builder`. Neither hap.py nor the builder
  reserves caller slots: a caller campaign running beside a sitting must
  leave room for both.
- `--happy-image`, `--bcftools`, `--tabix` and `--bgzip` name the tools;
  `tabix` (htslib 1.10 or later, which reads a braced contig name such as
  `{ctg:1}`) is required by the quality builder and the duplicate-allele
  report, and indexes the derived callers' VCFs, which `bgzip` compresses;
  `bcftools` also splits the truth near the duplicate-allele report's alleles.
- `--duplicate-truth-window` (bases, default 30) is how far either side of an
  allele written more than once the duplicate-allele report looks for another
  truth variant ([below](#alleles-written-more-than-once)).
- `--machine-config` names the machine configuration; `--tables-dir` and
  `--matrix-output` override the run config's outputs.

A tables directory belongs to the run config that first wrote it: another run
config aimed at it is refused, since each run rebuilds its tables from its own
matrix alone. The same holds for a full-coverage query cache directory.

A run config with `derived_callers` has them made, or reused, before hap.py
runs, and they are callers of every step after it: `--caller` selects them
too, the matrix lists them, and every table has their rows
([below](#derived-callers)).

### How the quality tables are built

`quality.tsv` and the five tables made from it are built one run, one cell
or one contig at a time, so the builder's memory does not grow with the
matrix: a whole-genome callset is millions of calls a run, and holding every
run's calls at once, as the builder once did, costs about half a kilobyte a
call -- terabytes over a matrix of a few hundred whole-genome runs.

0. **A scan per run.** Each run's VCF is read once for the alleles it
   writes more than once, beside its quality fragment
   (`<fragment cache root>/duplicate_alleles/<sample>/<caller>.json`: the
   coverage cell for a downsampled run, and for a full-coverage one the cell
   of the layout's label -- or, with a directory-named layout, the run's own
   directory), with a dependency manifest on the VCF, so it is read again
   only when the VCF changes. A sitting reads each scan once, before the
   accuracy table, and every table below reads such an allele under the
   toolkit's rule ([below](#alleles-written-more-than-once)). A record whose
   POS is not a number is refused there (`CALLER_VCF_ROW_INVALID`; a line of
   fewer than eight columns is no record, and is left to the readers that
   parse records), and a VCF cut short (a gzip stream that ends early) is
   `CALLER_VCF_UNREADABLE`.
1. **A fragment per run.** Each run's PASS calls, normalized into its query
   analysis BCF, are classified TP or FP against the sample's truth analysis
   BCF one contig at a time (the truth's keys on that contig are read through
   its index, `bcftools view -r`), and written to the run's quality fragment
   (`<cell>/quality/<sample>/<caller>.tsv`, or `.parquet`
   [as Parquet](#keeping-the-quality-table-as-parquet)) sorted as
   `quality.tsv` is. The
   sort holds at most 250,000 calls and spills sorted chunks beside the
   fragment, merged back in the order they were filled. A fragment is
   reused while its dependency manifest matches its inputs (the run's VCF and
   analysis BCF, the truth's, the reference and the confident BED), so a
   changed input rebuilds only its run's fragment, and only a sample with a
   stale fragment has its truth analysis BCF checked and its variants counted.
2. **`quality.tsv`** is the stable k-way merge of every run's fragment in job
   order (coverage, seed, sample, caller): a call several runs of one caller
   share keeps that order, exactly as a stable sort of all of them did. The
   rows are copied as the fragments hold them, and a fragment found unsorted
   is refused (`QUALITY_FRAGMENT_UNSORTED`). The merge is skipped when the
   table's dependency manifest already matches every fragment, the selection,
   the results layout and the run config -- which fix the job order -- so a
   sitting with no new fragment does not rewrite it. Kept as Parquet, there is
   no merge: the fragments are published as the dataset `quality/` instead.
3. **The truth, checked whole once.** Before any cell reads genotypes, each
   sample's truth VCF is read once, whole, in a streaming pass holding one
   contig's alleles: a malformed record, or an allele repeated on a contig
   (`Duplicate normalized allele`), is refused as it always was -- a caller's
   VCF may repeat an allele, a truth may not. The check is
   kept under `quality_cache/truth/` with a dependency manifest on the truth
   and its index, so it runs once per version of the truth, not per run. A
   truth of more than one contig without an index is refused
   (`TRUTH_VCF_INDEX_MISSING`); a single-contig one is read by scanning it.
4. **A cell at a time.** A cell is the runs sharing a run id, sample and
   coverage, one per caller: the group the QUAL histograms, sweeps and caller
   overlap are counted over. The cell's fragments are merged on the allele,
   which counts the overlap with no table of alleles, and keep one double per
   call for the QUAL histogram's scale and the sweep's grid; the QUALs are
   dropped once the cell's rows are made. Then the cell's caller VCFs are read
   side by side, a contig at a time: one read of the truth's genotypes on that
   contig (through its index with `tabix`; a contig named with a colon is
   braced, `{ctg:1}`) serves every caller of the cell, each run's allele
   statuses there come back from its fragment's byte range for the contig,
   and only a line whose allele the fragment classified has its GQ and DP
   parsed. GQ and DP are counted into running sums. Of an allele a VCF
   writes more than once, the first line is read and the others are counted
   and passed over.
5. **Kept between sittings.** Each cell's rows of the five tables are
   written as blocks under `quality_cache/cells/` in the tables directory,
   with a dependency manifest on the cell's fragments, its caller VCFs, the
   truth and its index, the overlap table's columns and the builder's
   version. A sitting rebuilds only the cells whose manifest no longer
   matches, and writes every table from all the cells' blocks, sorted by key,
   so the bytes do not depend on which cell was built when, or by which
   process. A sitting over an unchanged study reuses every fragment, keeps
   `quality.tsv` and builds no cell.

`--quality-jobs` builds fragments, checks truths and builds cells in that
many processes. The workers are spawned, not forked, and hand their results
back in order, at most twice as many in flight as there are workers.

**Disk.** The fragments and `quality.tsv` are both kept, at about 110 bytes a
call each: `quality.tsv` is the fragments' rows merged, so it is about as large
as all of them together -- about 200 GB over 228 whole-genome runs, which is
what [the Parquet storage](#keeping-the-quality-table-as-parquet) is for.
Before the merge the builder checks that the
fragments' size, plus 5%, is free in the tables directory, and refuses with
`QUALITY_DISK_SPACE_INSUFFICIENT` (naming what is needed and what is free)
otherwise; the old table is still there until the new one replaces it, and
the free space already leaves it out. Every table, fragment and cell is
written beside its target and moved over it when complete, so a failure --
a refusal halfway, a full disk, a kill -- leaves the previous one as it was.
Scratch goes beside what it is for, on the same filesystem, never to the
system's temporary directory: a fragment's sort spills and partial file
(`.<fragment>.tsv.*`, `.<fragment>.parquet.*`), an analysis BCF's filtered and normalized
intermediates (`.<name>.analysis_norm.bcf.*`, most of a gigabyte each for a
whole-genome callset), a table's partial file (`.<table>.tsv.*`) and a cell's
blocks being written (`quality_cache/cells/.cell-*`). A sitting takes a lock
on the tables directory (`.quality.lock`) and first removes what a killed one
left under exactly those names, and nothing else.

**Memory.** What a builder process holds is one run's sort chunk, one cell's
QUALs (8 bytes a call), or one contig's truth keys or genotypes and each run's
statuses there -- bounded by the largest contig's variant count, not by the
number of runs. Over whole-genome September per-sample callsets, each called
over the sample's confident BED, with the HG002 truth: a cell of four runs
(FreeBayes, GATK, DeepVariant, and the HG003 truth as a fourth "caller") took
744 s and peaked at 497 MB, where holding every run had taken 1017 s and
22.8 GB; the HG003 truth alone as the query, 183 s and 290 MB against 287 s and
9.9 GB. The builder's own thread time is about 186 s a run. A cell of three
of those runs (no truth as query) with `--quality-jobs 3` took 590 s, its
largest process 422 MB, against 1108 s and 18.8 GB; the next sitting over the
unchanged study took 0.6 s.

The tables are the bytes the in-memory builder wrote:
`tests/test_coverage_quality_golden.py` rebuilds a synthetic study of 45 runs
and compares every table with files that builder wrote, and the fragments
with their digests, with the bcftools, bgzip and tabix versions recorded
beside them.

### Alleles written more than once

A caller's normalized VCF (`bcftools norm -m -any`) may hold one allele -- one
`CHROM`, `POS`, `REF` and `ALT` -- in more than one record. A caller can do it
on purpose: one that calls a repeat through two paths and writes a record
from each, often with different genotypes. Another may simply write a record
twice. The tables used to refuse such a VCF (`Duplicate normalized allele`);
they now read it under one rule.

**The rule.** Every reader of a caller VCF reads the **first record of the
allele, in file order, and drops the others**, as `bcftools norm --rm-dup
exact` does: the quality fragment and `quality.tsv`, the genotype tables, the
false-negative SNP table (`build_false_negative_snps.py`), the Mendelian
builder ([mendelian.md](mendelian.md)) and the repeatability tables
([repeatability.md](repeatability.md)). So every table reads the VCF with its
repeats removed. Where the first record is one the quality tables do not
count -- a filtered record, or one whose genotype carries no ALT -- the allele
is absent from them, even when a later record of it would count: the first
record is the allele's. (The quality tables keep the analysis BCF's records,
which hold every PASS record carrying the ALT, and drop the later ones of an
allele and every one whose first record is not among them; an allele the
analysis BCF holds twice that the scan did not record -- one normalization
made a repeat of -- is refused, `DUPLICATE_ALLELE_NOT_SCANNED`. The
false-negative SNP table counts a truth SNP whose allele the run's first
record does not call as missed, from the same scan.) A truth VCF that
repeats an allele is still refused. hap.py is not one of these readers: it
is given a caller's VCF as written, and reconciles a repeated allele its own
way, so for a run that repeats an allele the accuracy tables and the quality
tables are made of other records; a derived caller with `keep: {first:
true}` (below) is the VCF the tables read, sent through hap.py.

What the rule dropped is never silent:

- the sitting prints, once for each run whose VCF repeats an allele,
  `WARNING [DUPLICATE_ALLELES_DROPPED] <VCF>: <n> records repeat an allele an
  earlier record already wrote (e.g. ...)`;
- that run's quality fragment records the rule and the count in its
  parameters (`"duplicate_alleles": {"rule": "keep_first", "dropped_records":
  n}`), so a fragment built before the rule is rebuilt once; a run that
  repeats no allele has the fragment, and the parameters, it always had;
- the sidecars of `quality.tsv` (or `quality.metadata.json`), of the two
  genotype tables and of `accuracy.tsv` carry `duplicate_alleles_dropped`,
  only when a run repeats an allele: `{"rule": "keep_first", "description":
  ..., "rule_applied": ..., "runs": [{"run_id", "sample_id", "caller",
  "coverage", "seed", "dropped_records"}, ...]}` -- `rule_applied` is `false`
  on `accuracy.tsv`'s, whose hap.py read every record;
- the Mendelian tables' sidecars carry the same key, with each member VCF
  that repeats an allele (`sample_id`, `vcf`) and the merged trio's rows
  dropped (`merged_site_rows_dropped`), and the repeatability dashboard
  tables' sidecar `run.duplicate_alleles_dropped`, with each replicate VCF
  (`sample_id`, `caller`, `replicate`, `vcf`), each only when something was
  dropped, with the same warning on stderr; the false-negative SNP
  fragments name the alleles a run hides in their parameters;
- and the report below lists every record.

The VCF must be sorted, as every tabix-indexed one is: the scan finds an
allele's records by position, and refuses a contig that comes back or a
position that goes back (`CALLER_VCF_UNSORTED`).

**The report.** The quality stage writes two tables beside the others, from
each run's scan, the sample's truth VCF, the reference and its confident BED
(they are reused while their sidecars record the same scans, truth, reference,
BED, classes, window, storage and selection, and rebuilt with
`--force-quality`), a run at a time:

`duplicate_allele_sites.tsv` (`duplicate-allele-sites-v1`; with
`outputs.quality_storage: parquet`, `duplicate_allele_sites.parquet`, typed):
one row per record of every allele a run writes more than once.

| Column | Content |
| --- | --- |
| `dataset`, `run_id`, `sample_id`, `caller`, `coverage`, `seed`, `full_coverage` | the run: its cell is its coverage and seed, or the full-coverage arm |
| `chrom`, `pos`, `ref`, `alt` | the allele |
| `record_ordinal` | the record's place among the allele's records, in file order, from 1 |
| `record_class` | its class: the run config's `duplicate_allele_classes` label for the caller, or `record_<ordinal>` without one |
| `kept` | whether it is the record the tables read (the first) |
| `filter`, `qual`, `gt`, `gq`, `dp` | the record's FILTER, QUAL and its sample's GT, GQ and DP, as every genotype reader reads them -- a GQ estimated from GL or PL where none is written (null when absent) |
| `dosage` | copies of the ALT the record's diploid GT carries (null when it is not diploid, or an allele of it is missing) |
| `truth_gt`, `truth_dosage` | the truth's GT of exactly this allele and its copies of it, from the truth near the allele split into biallelic records and normalized against the reference (`bcftools norm -m -any -f`): one ALT of a multiallelic truth record is found, its other ALTs read as the reference -- 0 when the truth has no record of it |
| `in_confident` | whether the allele's REF span meets the sample's confident BED, as the quality tables' `bcftools view -R` keeps it |
| `correct` | whether the record's dosage is the truth's -- a comparison of copies of the ALT, not of the genotypes as written; judged inside the confident region only (null outside it, or without a dosage) |
| `truth_nearby`, `truth_nearby_variants` | whether the split truth has a record other than exactly this allele whose REF span meets `--duplicate-truth-window` bases (default 30) either side of the allele's; and then the truth's records there, as written, but for one written exactly as the allele, as `pos:REF>ALT:GT;...` -- where the records may describe a truth event another way |

`duplicate_allele_summary.tsv` (`duplicate-allele-summary-v1`): per run, an
`ALL` row -- always, so a run that repeats nothing says 0 -- and a row per
record class it has.

| Column | Content |
| --- | --- |
| `duplicated_alleles` | the alleles written more than once (with a record of the class) |
| `records`, `records_dropped` | their records (of the class), and those the rule drops |
| `genotype_disagreements` | of those alleles, the ones whose records disagree in genotype, phase and allele order aside |
| `alleles_in_confident` | of those alleles, the ones in the confident region |
| `correct_records` | the records (of the class) that are correct |
| `only_class_correct` | the alleles where this class alone is correct; on the `ALL` row, those where exactly one class is |

**Classes.** `duplicate_allele_classes`, optional and keyed by caller, labels
a caller's records by whether their INFO holds a key (written with a value or
as a flag, whatever the value):

```yaml
duplicate_allele_classes:
  <caller>:
    info_present: <INFO key>   # a record whose INFO has this key ...
    present: <label>           # ... is labelled so,
    absent: <other label>      # any other this way
```

It names only callers of `callers`, each with exactly those three keys and
two different labels, neither `ALL` (the summary's row of every class) nor
starting with `record_` (the ordinal labels); anything else is refused
(`COVERAGE_BENCHMARK_CONFIG_INVALID`, naming the field). It changes the
report's labels and nothing else: no run, fragment or other table.

#### Derived callers

A derived caller is a pseudo-caller: a caller's VCF with each allele written
more than once reduced to one record, chosen by a rule of its own. Two of
them, one per path, compare a caller's two ways of calling the same alleles
through hap.py and every table; a third shows hap.py the VCF the other
tables read:

```yaml
derived_callers:
  <caller>_<one path>:
    from: <caller>
    duplicate_alleles: {keep: {info_absent: <INFO key>}}
  <caller>_<other path>:
    from: <caller>
    duplicate_alleles: {keep: {info_present: <INFO key>}}
  <caller>_first:
    from: <caller>
    duplicate_alleles: {keep: {first: true}}
```

Of each allele written more than once, the derived caller keeps the first
record, in file order, that `keep` selects -- `first: true` (any record, so
the first), `info_present` (its INFO has the key) or `info_absent` (it has
not) -- or, when none does, the first record, counted as `no_match`. Every
other record is the base's, line for line, so a derived caller differs from
its base only where the base repeats an allele. The header gains one line,
`##derivedCaller=<ID=...,From=...,Keep=...,NoMatch=first>`.

Refused (`COVERAGE_BENCHMARK_CONFIG_INVALID`, naming the field): a name that
is a caller's, that is not a directory name (letters, digits, `.`, `_`, `-`),
that is a directory the results layout keeps beside the callers'
(`run_paths.RESERVED_RUN_DIRECTORY_NAMES`: `benchmark`, `accuracy`,
`accuracy_by_stratum`, `quality`, `duplicate_alleles`, `detail`, `cache`,
`manifests`, `logs`), or whose full-coverage directory the layout spells
otherwise; a `from` that is not one of `callers` (a derived caller is not a
base); a `keep` without exactly one selector, an unknown selector, an empty
key, `first` other than `true`, or any key the block does not define. A
derived caller is not a caller to call: `run_coverage_robustness_callers.py`
reads `callers` alone, and `caller_settings` may not name one.

**Built before hap.py.** Every sitting of `run_coverage_benchmarks.py` makes
each selected derived caller's runs -- in every downsampled cell and in the
full-coverage arm -- from its base run, before hap.py, one after another in
the runner's process. A run sits where any caller's run of that cell does:
`<coverage run>/<derived caller>/<sample>/normalized.vcf.gz` (compressed by
`bgzip`) and its `.tbi` (`tabix -p vcf`), or
`<run_directory>/<derived caller>/<sample>/` at full coverage; so hap.py, the
analysis BCFs, the quality fragments and every table find it as they find a
caller's. Beside them, `derived_caller.json` (`derived-caller-run-v1`)
records what it was made from and how:

```json
{
  "schema_version": "derived-caller-run-v1",
  "derived_caller": "<name>",
  "derived_from": {
    "caller": "<base>",
    "run_dir": "<base run directory>",
    "vcf": {"path": "...", "sha256": "...", "size_bytes": 0, "mtime_ns": 0},
    "run_metadata": {"run_id": "...", "sample_id": "...", "caller": "...", "caller_version": "..."}
  },
  "rule": {"version": 2, "duplicate_alleles": {"keep": {"info_absent": "<INFO key>"}, "no_match": "first"}},
  "counts": {"records_in": 0, "records_out": 0, "duplicate_groups": 0, "dropped_records": 0, "no_match_groups": 0},
  "outputs": {"vcf": {"path": "...", "sha256": "...", "size_bytes": 0, "mtime_ns": 0}, "index": {"path": "...", "size_bytes": 0, "mtime_ns": 0}},
  "toolkit": {"package_version": "...", "repository": "...", "commit": "...", "commit_time": "...", "tracked_files_clean": true},
  "created_time_utc": "..."
}
```

`derived_from.run_metadata` copies the base run's identity from its
`run_metadata.json` (run id, sample, caller, version, binary sha256,
interface version), for provenance; `toolkit` names the toolkit that derived,
its commit and whether its tracked files differed from it. A run is reused
(`REUSE derived caller ...`) while its provenance records the base VCF as it
is now -- by sha256, recomputed only when the file's size or modification
time changed -- and the same rule, and its VCF and index are as recorded;
otherwise it is made again (`BUILD derived caller ...`, with its counts).

A build holds a lock in the run's directory (`.derived_caller.lock`; a
second sitting building it is refused, `DERIVED_CALLER_BUSY`). Everything
that only reads -- the directory's check, the base VCF's fingerprint and
sha256, the toolkit's identity -- comes before the directory is touched. The
VCF is written and indexed in a scratch directory inside the run's
(`.derive-*`; any left by a killed build is removed under the lock), the
base VCF checked unchanged since it was first fingerprinted
(`DERIVED_CALLER_BASE_CHANGED` otherwise: nothing is replaced, and the next
sitting builds from the VCF its caller finished), a pending marker written
(`.derived_caller.pending`), the old provenance removed, the VCF and index
moved into place, the provenance written and the marker removed: a sitting
killed anywhere leaves a run that reads as stale and rebuildable, never as
current. A base run that cannot be derived from -- no normalized VCF, no
`exit_status.json` (it has not finished), or one that does not say `success:
true` -- derives nothing: the derived run left from an earlier base is
removed (`SKIP derived caller ...`, saying why), and hap.py, the accuracy,
the quality and the tier-2 stages and the matrix skip that derived caller's
job for the sitting, as a job without a built run.

A derived VCF made again, or removed, takes along what was measured of the
previous one: its hap.py summary and extended counts, the records of the
strata and regions hap.py ran with, and its accuracy and per-stratum
fragments (`REMOVE ... (of the derived caller's previous VCF)`), so the
sitting runs hap.py on the new VCF and rebuilds them. (A caller's run, by
contrast, keeps its hap.py summary until `--force`.)

A derived caller writes only its three files, and never into a directory it
did not make: one that holds anything else, or those files without a
provenance or pending marker of that derived caller, is refused before
anything is written or removed (`DERIVED_CALLER_DIRECTORY_NOT_DERIVED`,
naming the directory and what is in it). A VCF tabix cannot index is
`DERIVED_CALLER_INDEX_FAILED`; a bgzip that cannot start or fails,
`BGZIP_UNAVAILABLE` or `BGZIP_FAILED`; an unsorted base,
`CALLER_VCF_UNSORTED`; a base with a line that is no record (fewer than
eight columns, which a derived VCF would otherwise drop silently) or a POS
that is not a number, `CALLER_VCF_ROW_INVALID`; one cut short,
`CALLER_VCF_UNREADABLE`.

**What it costs.** A derived caller ran nothing: it has no `run_metadata.json`
and no row in `run_resources.tsv` ([below](#run-resources)) -- its cost is its
base caller's. Its matrix entry says where it came from (`derived_from`: the
base caller, the rule, and its provenance's path), and the run manifest
(`run_manifest.py`) lists it from its provenance, with status `derived` and
its `derived_from`.

**Where it shows.** The tables carry it as a caller: `accuracy.tsv`,
`accuracy_by_stratum.tsv`, `quality.tsv`, the genotype and QUAL tables and
the duplicate-allele report (a summary row of zeros). The caller-overlap
table counts the callers alone: a derived caller shares nearly every call
with its base, and a column of its own would only split each count. The
sidecars of `accuracy.tsv`, `accuracy_by_stratum.tsv`, the quality table and
the report record the derived callers under `derived_callers` -- only when
there are any, so a run config without them writes the sidecars it always
wrote -- and the trio dashboards read them there to show each beside its
base caller ([dashboards.md](dashboards.md#derived-callers-and-alleles-written-more-than-once)).
The Mendelian builder reads a derived caller's VCFs by their paths, like any
caller's ([mendelian.md](mendelian.md)).

Adding either block to a run config changes no fingerprint of a caller's run:
its hap.py outputs, accuracy fragment, analysis BCF and quality fragment are
reused as they are; the tables over the selection gain the derived callers'
rows.

### Keeping the quality table as Parquet

`quality.tsv` and the fragments it is merged from are each about 110 bytes a
call, and a whole-genome run is millions of calls. A run config can keep the
table as Parquet instead, under its `outputs`:

```yaml
outputs:
  tables_directory: coverage_benchmark/tables
  matrix: coverage_benchmark.matrix.local.yaml
  quality_storage: parquet   # tsv, the default, when left out or null
```

`""`, `false` and `0` are refused (`COVERAGE_BENCHMARK_CONFIG_INVALID`): only
`null`, or no key, means the default.

- **`tsv`** (the default): everything above, byte for byte, and every
  existing fragment stays fresh.
- **`parquet`**: each run's fragment is `<cell>/quality/<sample>/<caller>.parquet`:
  the TSV fragment's rows in its order -- ties included -- as typed columns
  (QUAL and coverage as doubles, which give back the text Python wrote,
  positions and totals as 64-bit integers, the rest as text;
  dictionary-encoded but for the mostly distinct positions, stored as deltas,
  and QUALs), zstd-compressed, in row groups of at most a million rows that
  end where the variant type or contig changes, a short contig sharing one
  with its neighbours. The file records which contigs each row group holds,
  and the genotype walk reads a contig's statuses from its own row groups;
  each fragment's schema (`quality-parquet-v1`) is checked when it is read
  (`QUALITY_FRAGMENT_SCHEMA_INVALID`, `QUALITY_FRAGMENT_UNREADABLE`). A QUAL
  or coverage that is not a float -- an integer, a boolean -- is refused
  (`QUALITY_RECORD_NOT_FLOAT`): the TSV would spell it otherwise. The
  fragment's dependency manifest names the storage, so switching it rebuilds
  every fragment. `quality.tsv` is not written: the table is the dataset
  `quality/` in the tables directory, one plain directory per caller and
  sample, `quality/<caller>/<sample>/<run id>.parquet` (each name
  percent-encoded, none starting with `.` or `_`), and its files are the
  fragments themselves, hard-linked: the table takes no disk of its own.
  Files of runs no longer selected -- after a restricted sitting, say -- are
  removed from the dataset, as the TSV merge leaves them out of `quality.tsv`.

**Hard links.** A dataset file and its fragment are one file with two names.
Deleting `quality/` frees nothing while the fragments are there, `du` over
both counts the bytes twice (`du` over their common parent counts them once),
and neither may be rewritten in place: every writer here writes a new file
and moves it over the old one, which leaves the other name on the old bytes
until the next sitting links it again. A sitting links a file where it is not
already the fragment's own (`os.path.samefile`) and, where the filesystem
refuses the link (another filesystem, too many links, links not allowed),
copies it instead, checking the free space for each copy first
(`QUALITY_DISK_SPACE_INSUFFICIENT`); a copy of the fragment as it is is kept.
Keep the fragment caches (the results root) and the tables directory on one
writable filesystem: then the dataset costs no extra disk, and nothing is
copied.

**The sidecar.** `quality.metadata.json`, beside `quality/`, is the
dependency manifest the runner writes for every table (the fragments and the
dataset's files fingerprinted, the selection, the results layout and the run
config), with the dataset's record under `dataset`
(`tables_io.dataset_record`): its schema version (`quality-parquet-v1`, and
the rows' own `giab-allele-quality-v2`), its layout (`directories`) and
partitioning (`caller`, `sample_id`), its rows, and each file in job order
with its path, caller, sample, run id, coverage, seed, rows and size. A
sitting whose sidecar already matches publishes nothing; `--force-quality`,
or a sidecar of another results layout or run config, publishes again. A
sitting that publishes removes the sidecar before it changes `quality/` and
writes it last, so a dataset without its sidecar is one being published, or
whose publishing was interrupted, and every reader here refuses it
(`QUALITY_DATASET_INCOMPLETE`); the next sitting completes it. Do not read
the dataset while a sitting runs, and read it through its sidecar's list of
files, which the helper below checks against what is on disk. The QUAL
histograms, sweeps, caller overlap and genotype tables stay TSV and are the
same bytes in either storage; only their sidecars name the dataset's sidecar
as their source instead of `quality.tsv`.

**Reading it.** The directories are plain, not hive's `caller=<caller>`:
`caller` and `sample_id` are text columns of every file, and a hive layout
would make readers add them again with a type guessed from the directory
names, which `pyarrow.parquet.read_table` refuses against the files' own and
which reads a sample named `007` as the number 7. Any Parquet reader reads
the files as they are. The helper reads the runs asked for from the sidecar's
list, after checking each file's rows and size against it
(`QUALITY_DATASET_STALE`), and returns a `pyarrow.dataset` with the
fragments' schema:

```python
from snp_pipeline.benchmark.quality_parquet import open_quality_dataset
quality = open_quality_dataset("<tables>", callers=["<caller>"], samples=["<sample>"])
for batch in quality.to_batches(columns=["chrom", "pos", "status", "qual"]):
    ...
```

A whole-genome dataset does not fit in memory: filter it, or scan it a batch
at a time. `tables_io.open_dataset` does the same for any dataset of this
layout.

**The export.** A reader that needs the TSV gets it from the export, which
merges the runs asked for -- every run by default -- in the recorded job
order, by the merge the TSV storage uses, so the file is byte for byte the
`quality.tsv` that storage writes for those runs:

```bash
uv run python -m snp_pipeline.benchmark.quality_parquet export \
  --tables-dir <tables> --caller <caller> --sample <sample> --run-id <run id> \
  --output <file>.tsv
```

Each filter may be repeated. It holds the tables directory's quality lock,
shared with other exports: it does not read while a sitting builds the
tables, and a sitting does not start while it reads (`QUALITY_TABLES_BUSY`).
It refuses a value the dataset does not hold
(`QUALITY_EXPORT_SELECTION_UNKNOWN`), a dataset without its sidecar
(`QUALITY_DATASET_MISSING`, or `QUALITY_DATASET_INCOMPLETE` while it is being
published), a sidecar this toolkit does not read -- unreadable, of another
schema version or partitioning, a file entry of another shape
(`QUALITY_DATASET_INVALID`) -- a file that is missing, unreadable or not of
the rows and size recorded (`QUALITY_DATASET_STALE`), and a write that the
free space of the output's directory cannot hold: the larger of 25 times the
selected files' bytes and 128 bytes a row (`QUALITY_DISK_SPACE_INSUFFICIENT`).
The output is written beside itself and replaces the previous file only when
complete. Its sidecar, written last, records the dataset's sidecar and its
sha256, the selection, whether it holds every run, and the dataset's results
layout and run config.

**An export is a snapshot.** Every reader of a `quality.tsv` -- the trio
summary tables, the trio page -- refuses an export once the dataset is
published again (its sidecar's sha256 differs: `QUALITY_EXPORT_STALE`, naming
the command that exports the same runs again), and an export of some runs
where it would present them as the whole table (`QUALITY_EXPORT_PARTIAL`):
the trio summary takes one only with `--allow-partial-quality`, and the trio
page reads one and names the runs it holds. A sitting leaves an export alone
-- it is the user's file -- and prints `STALE quality.tsv export ...` when
the one in the tables directory no longer matches the dataset. The ownership
check reads the export's run config as it does `quality.tsv`'s; the layout
checks of the HipSTR and SSR stages read the dataset's sidecar, not an
export's, while the dataset is there.

**Switching storage.** A sitting removes the other storage's table as soon
as its own is published -- `quality.tsv` and its sidecar (not an export), or
the dataset and its sidecar -- and the other storage's fragments of the runs
it selected, with their manifests, once the dashboard tables are built: every
switch rebuilds every fragment, and frees the disk the other storage held. A
`quality.tsv` the TSV storage wrote beside the dataset -- a switching sitting
interrupted between the two -- is refused by every reader
(`QUALITY_TABLE_AMBIGUOUS`) until the next sitting.

The readers of `quality.tsv` that would load it whole -- the trio summary
tables (`build_trio_summary_tables.py`) and the trio page
(`marimo/trio_dashboard.py`) -- refuse a tables directory that keeps the
dataset and no `quality.tsv`, with `QUALITY_TABLE_IN_PARQUET` and what to do
instead: the summary, an export named with `--quality` ([trio_summary.md](trio_summary.md));
the page, an export of a few runs to `<tables>/quality.tsv`
([dashboards.md](dashboards.md)). The run manifest lists the dataset from its
sidecar as `quality`, and an exported `quality.tsv` as `quality_export`.

**Workers.** A builder worker of a Parquet sitting runs Arrow with one
computation thread and one I/O thread, so `--quality-jobs` workers use that
many threads. Arrow's allocator keeps memory it freed for reuse, so a
worker's resident size stays near the largest it needed -- a row group of the
fragment it writes, a batch of each fragment it reads -- rather than its live
bytes.

**Disk and time.** Measured on a synthetic whole-genome sample -- a truth of
4.2M variants and three callers' 4.2-4.4M calls each on the real GRCh38 chr1-22
bases, with the QUAL text of GATK (two decimals), FreeBayes (six significant
digits) and DeepVariant (one decimal) -- run as one cell with
`--quality-jobs 3`:

| | TSV | Parquet |
| --- | --- | --- |
| fragments | 1,436 MB (113 bytes a call) | 80 MB (6.3 bytes a call: 4.9 to 7.9 by caller) |
| per-call table | `quality.tsv`, 1,436 MB | the fragments, hard-linked: 0 bytes more |
| sitting from scratch | 357 s, largest process 442 MB | 333 s, largest process 491 MB |
| the next, unchanged sitting | | 0.6 s |
| export of the whole table (12.7M rows) | | 52 s, 116 MB, identical to `quality.tsv` |

These are synthetic measurements, and what follows is projected from them,
not measured on a study. The dashboard tables were identical. Over the 898M
calls of 228 whole-genome runs that is ~200 GB as TSV and ~6 GB as Parquet. A
cell pass reads a Parquet fragment's fields without making its lines, in
batches of 8,192 rows: over three synthetic runs of a million calls each it
took 13.9 s against 11.7 s for TSV (18.8 s before it skipped the lines), so
the three whole-genome runs measured above, 75 s against 46 s then, should
take about 55 s; the sitting makes it up by not merging. A merge holds about
2.4 MB per fragment it reads, so the export of 228 runs holds about 0.55 GB;
it writes about 4 µs a row, an hour for the whole table.

### The results layout

The run config's `full_coverage` block is the study's results layout, and its
one declaration. The runner records it in the sidecars of `accuracy.tsv` and
`quality.tsv` (or of the Parquet dataset, `quality.metadata.json`), and the
table readers take it from there: the dashboards, the
caller-version comparison, the false-negative builder and the INDEL error
trace. The HipSTR and SSR run configs take it from the coverage run config
they name (`results_layout:`) instead. Tables written before the layout was recorded carry none,
and those readers say so: rebuild them with `--skip-happy`, which reuses every
hap.py summary and rewrites the tables byte for byte, then rebuild the
caller-version comparison and the trio summary tables so their sidecars carry
it too.

**A study without a full-coverage arm** -- callers compared on downsampled
alignments only -- leaves the `full_coverage` block out (or writes it
`null`), in v1 and v2 alike. Its matrix is the downsampled arm alone, so a
sitting with no `--coverage` runs every downsampled coverage and no other;
one of the two arms is required (`COVERAGE_BENCHMARK_CONFIG_INVALID`). The
sidecars record the layout as `{"schema_version": "results-layout-v3",
"full_coverage": null}`, which every reader takes to mean that no coverage
is the full one: the runs are found where downsampled runs are, and the
runner claims no query cache directory. The new schema version is what
keeps readers older than this toolkit safe: they accept v1 and v2 alone, so
they refuse such a layout by its version rather than misread the null.
Readers accept v1, v2 and v3, a v3 record that carries an arm reading as
v2 does, and a v2 record with `full_coverage: null`, as development builds
wrote it, reading as v3. What needs the arm refuses such a
layout by name: the HipSTR and SSR run configs that name it as their
`results_layout`, and anything asking the layout for the arm's directory or
run ids (`RESULTS_LAYOUT_NO_FULL_COVERAGE`). The trio summary's runtime
panel, which reads the full-coverage runs only, says so; the per-sample
page's run resources panel shows every coverage
([below](#run-resources)). A run config that has the block is unchanged:
its tables and sidecars, the `results-layout-v2` record included, are byte
for byte what they were.

### Per-stratum accuracy

When the run config names a stratification set (`regions.stratification`, or v1's `stratification_set`), every hap.py run is given
`--stratification` with its sample's strata, and the runner writes
`accuracy_by_stratum.tsv`. The source, the set, its pins, the `pin` and
`verify` commands and what each refuses are the toolkit's generic mechanism,
documented in
[input_preparation.md](input_preparation.md#stratification-sets); this
section is what the runner does with it.

**When the set is checked.** Once per invocation that uses strata -- one
that runs hap.py, or builds the table -- before any work: the set's source must
not declare a `reference` other than the dataset's
(`STRATIFICATION_SOURCE_REFERENCE_MISMATCH`), every sample of the run config
must be listed and get a stratum, and the selection and every file must match
the pins (each refusal with its code, as `verify` gives it). A
`--skip-happy --skip-accuracy` invocation does not read the strata.

**What hap.py gets.** Each sample's stratification TSV is written under the
results root, at
`stratification/<set name>/<sample>.<first 16 hex digits of its sha256>.happy.tsv`,
each path spelt as hap.py's container sees it. The command is the one
without a set with `--stratification <TSV>` added at the end; the TSV and
every stratum file are mounted like any other input, one read-only mount per
directory outside the workspace, so a hundred strata in ten directories are
ten mounts. Before a stratified run, its old record, `summary.csv` and
`extended.csv` are removed, so a hap.py that fails, or exits 0 without
writing one of them, leaves no old output under a new record (without a set,
only a stale record is removed, and the summary is replaced as hap.py
replaces it). After it, `<prefix>.stratification.json`
(`happy-stratification-record-v1`) records the sample's strata -- each one's
id, path relative to the index, size and sha256, in order -- and, as
provenance only, the set's name, source and pins sha256 and the TSV's path,
sha256 and number of strata.

**Reuse.** With a set, an existing hap.py summary is reused only when its
record lists the sample's strata as the set pins them now: the record's
schema and that list are compared, nothing else. Renaming the set, adding a
sample to it, changing another sample's strata, or reaching the release
through another path (another root, relative or absolute, another workspace)
reuses every output, once the set is re-pinned; changing one of the sample's
own strata -- a file's content, one added or removed, their order -- does
not. Any output whose record is missing or lists other strata -- outputs of
other strata, or made without a set -- is refused before anything runs, all
of them named (`HAPPY_STRATIFICATION_MISMATCH`): `--force` runs hap.py again
for the selection (narrow it with `--sample`, `--caller`, `--coverage` and
`--seed`). A `--skip-happy` run refuses the same outputs before it writes the
matrix or any table, so a refusal leaves every table as it was. Without a
set, an existing summary is reused as always, whatever record lies beside it.

**The table.** `accuracy_by_stratum.tsv` (`accuracy-by-stratum-v1`) has one
row per run, stratum, variant type (SNP, INDEL) and filter (`ALL`, `PASS`):
the columns of `accuracy.tsv`, with `region_stratum` still the run config's
label for the regions hap.py evaluated in, plus `stratum_id`,
`stratum_bases` (hap.py's `Subset.Size`) and `stratum_confident_bases`
(`Subset.IS_CONF.Size`, the stratum's bases inside the confident BED). The
rows are hap.py's `extended.csv` rows whose `Subset` is one of the sample's
strata, with `Subtype`, `Genotype` and `QQ` `*`, counted by the rules of
`accuracy.tsv` (`query_tp` is `QUERY.TOTAL - QUERY.FP - QUERY.UNK`). hap.py
writes the rows of a variant type only when the truth or the query has one --
a run without any INDEL has no INDEL row, not even the whole region's `*` --
and then reports every stratum it is given, with zero counts when the stratum
holds no variant. So a stratum is required for each type and filter the `*`
rows have, and one missing there is refused
(`HAPPY_EXTENDED_STRATUM_MISSING`); an `extended.csv` without any `*` row is
refused too (`HAPPY_EXTENDED_WHOLE_MISSING`). Query calls outside the
confident BED are `UNK`, in the whole and in every stratum that holds them;
so where strata partition the confident regions, their `truth_tp`,
`query_tp`, `fp` and `fn` add up to the run's `accuracy.tsv` row, and their
`QUERY.TOTAL` need not. Each job's rows are cached as a fragment, under
`<cell>/accuracy_by_stratum/<sample>/<caller>.tsv` beside its accuracy
fragment, and rebuilt when its `extended.csv` or its record changes, when
the set's name or pins or the sample's strata change, or with
`--force-accuracy`. `--skip-accuracy` skips the table too. The sidecar
records the set's name, source and pins sha256, and a sha256 of each
sample's strata; and, under `stratum_index`, every stratum of the set in the
pins' order as `{"stratum_id", "path", "group"}` -- its file's path in the
index, whose first directory is its family on the pages, and the `group:`
label its selector gave it, or null. The table's columns and bytes do not
change; a sidecar written before `stratum_index` lacks it, and the pages fall
back to grouping strata by their ids' leading letters.

A build of the table that fails after that check removes the table and its
sidecar, which would otherwise describe other runs. A run config without a
set removes an `accuracy_by_stratum.tsv` an earlier run left in its tables
directory, even with `--skip-accuracy`. No other table, sidecar or matrix
changes with a set: `accuracy.tsv` is byte for byte the one a run without it
writes, given the same `summary.csv`, and hap.py's `summary.csv` is itself
the same with `--stratification` and without -- checked byte for byte on a
synthetic run with hap.py v0.3.12 (`tests/fixtures/happy_stratified_edge`),
not on whole-genome data. The per-sample trio page draws it
([dashboards.md](dashboards.md#per-stratum-accuracy-and-run-resources)).

**Not measured yet.** The cost of about a hundred whole-genome strata:
hap.py's time and peak memory per job with them (for about a hundred GIAB
v3.3 strata, about 1 GB of gzipped BEDs per sample, which every job reads) at
the planned `--jobs`; the size of each
`extended.csv`; and the size of hap.py's annotated output VCF, whose `Regions`
INFO lists every stratum a record lies in.

### Run resources

Every sitting -- with `--skip-accuracy` too: it reads a few small files --
rewrites `run_resources.tsv` (`run-resources-v1`, `benchmark/run_resources.py`):
one row per selected run of a caller (a derived caller ran nothing and has
none, [above](#derived-callers)), in the accuracy table's order, from the record in
the run's directory -- the directory its query VCF is in
(`<coverage run>/<caller>/<sample>/`, or the full-coverage arm's
`<run_directory>/<caller>/<sample>/`). Its sidecar names the records read and
the results layout. A table that cannot be written (or an input that cannot
be fingerprinted) is a `WARNING` on stderr, and the stale table and sidecar
are removed; the sitting goes on.

| Column | Content |
| --- | --- |
| `run_id`, `caller`, `sample_id`, `coverage`, `replicate`, `seed` | the run, as `accuracy.tsv` names it |
| `source` | the record read: `run_metadata.json`, `run_resources.json`, or `none` |
| `missing_fields` | which of `duration_seconds`, `max_rss_mb`, `mean_cpu_percent`, `declared_threads`, `host` the row lacks -- all five for `none` |
| `host` | the machine (`run_metadata.json`'s `host.hostname`; runs made before it was recorded have none) |
| `duration_seconds`, `max_rss_mb`, `mean_cpu_percent` | wall time (seconds), peak resident memory (MiB), mean CPU use (100 per busy core) |
| `cpu_hours` | wall hours times `mean_cpu_percent / 100`, when both are known; never inferred from the threads |
| `declared_threads` | the threads the run was given |
| `concurrent_jobs` | the jobs on the machine when the run started, itself included: a managed run's `caller_slot.admitted_beside.count` + 1, or a hand record's `concurrent_jobs` |
| `caller_stages` | each completed stage's seconds, `[{"name", "seconds"}]` as compact JSON (pop_var_caller's `generate-psps`, `estimate-parameters`, `call-from-psps`; or a hand record's `stages`) |
| `caller_parameters_source`, `caller_parameters_sha256` | where pop_var_caller's numbers came from (`defaults`, `fit` or `file`) and the file's sha256 |
| `note` | what was ignored, invalid, failed or unreadable, and a hand record's own note |
| `run_dir` | the run's directory, relative to the results root |

Nothing is required: a run without a record, an unreadable record or one
without some field is a row with those values empty that says so -- never a
refusal. A value is used when it is a finite, non-negative number (a whole
number of at least 1 for threads and jobs) or a non-blank string; a
boolean, NaN, infinity, a negative number, a number written as text or a
blank string is read as missing and named in `note` (`invalid
duration_seconds: -5`). A null is "not measured": missing, with no note. A
stage with a non-zero `exit_code` failed: it is left out of `caller_stages`
and named in the note. An unreadable `run_metadata.json` (not JSON, or not an
object) is noted, and a valid `run_resources.json` beside it is read instead.

A run made outside the managed runner -- by hand, with `/usr/bin/time`, say --
records itself in a file of its own, beside the VCF the benchmark reads:
`<run directory>/run_resources.json`, a JSON object whose keys are all
optional (`run-resources-input-v1`). Without `duration_seconds` the run has no
wall time, and no CPU-hours: the pages leave it out of their means and say
so.

```json
{
  "schema_version": "run-resources-input-v1",
  "duration_seconds": 5400,
  "max_rss_mb": 30720,
  "mean_cpu_percent": 1450,
  "threads": 16,
  "concurrent_jobs": 1,
  "host": "<machine name>",
  "stages": [
    {"name": "generate-psps", "seconds": 4200},
    {"name": "call-from-psps", "seconds": 1100, "exit_code": 0}
  ],
  "note": "run by hand with /usr/bin/time -v"
}
```

`duration_seconds` (seconds), `max_rss_mb` (MiB: 1024 x 1024 bytes) and
`mean_cpu_percent` are numbers (null when not measured), `threads` and
`concurrent_jobs` whole numbers, `host` and `note` strings, `stages` a list of
`{name, seconds[, exit_code]}`. From GNU `/usr/bin/time -v`:

| `/usr/bin/time -v` prints | key |
| --- | --- |
| `Elapsed (wall clock) time (h:mm:ss or m:ss)` | `duration_seconds`, converted to seconds |
| `Maximum resident set size (kbytes)` | `max_rss_mb` = kbytes / 1024 |
| `Percent of CPU this job got` | `mean_cpu_percent`, without the `%` |

Name a stage as the managed runner does -- for pop_var_caller
`generate-psps`, `estimate-parameters` and `call-from-psps`, the names
`run_pop_var_caller.sh` records -- so it stacks beside the managed runs'
stages. An unknown key is ignored and named in the note. A `run_metadata.json`
in the same directory wins, and the note says the hand record was not read.

### Detail draws (tier 2)

A v2 run config whose `regions.detail` names a draw set
(`region-draw-set-v1`, written by `build_region_sample.py grid --draw-set`)
gets a second tier of tables. Tier 1 -- hap.py with `-f` the confident BED
(and `--stratification` with a set), the analysis BCFs over the confident
BED, the quality fragments, `accuracy.tsv`, the quality table and the five
dashboard tables -- is exactly what it is without one: byte for byte the
tables of the same run config without `detail`. Tier 2 runs neither hap.py
nor a caller: it restricts what tier 1 stored to each draw.

#### Which number to quote

- **Headline accuracy is tier 1**: `accuracy.tsv` and, per hap.py stratum,
  `accuracy_by_stratum.tsv`. They are exact counts over the confident BED,
  with no sampling error and so no interval.
- **Tier 2's estimates** (`accuracy_detail_estimates.tsv`) are, for now, for
  the parts of the draw set's priority partition and for calibrating the
  sampling itself. Their interval is for the census of the **frame** -- the
  draw set's frame, or one of its parts -- not for `accuracy.tsv`'s number
  over the confident BED, which is another domain.
- A `sampling_stratum` is a **part** of the partition: a stratum less every
  higher-priority one, inside the frame. It is not the hap.py stratum of the
  same id in `accuracy_by_stratum.tsv`.
- Quote the **primary draw** (`is_primary` true) with its interval, or the
  **mean of the draws** with its standard error (`draws_mean`,
  `draws_mean_se` and its interval, in `detail_draw_spread.tsv`); say which.
- Leave out, or flag, estimates with `few_events` true (fewer than 20 events
  in their denominator), and read `nonzero_units` before trusting a small
  interval.

#### Draws, regions and counts

**The draw axis.** Each draw is labelled `<draw set>/d<seed>`
(`toy_draws/d42`), as the draw set records it: the `region_draw` column of
every tier-2 table, as text, unique across draw sets. Run ids do not change:
a tier-2 row's key is `(run_id, region_draw)`. Each draw set's tables are
under `detail/<draw set>/` in the tables directory.

**What a draw is for a sample.** `detail/<draw set>/regions/d<seed>/<sample>.tsv`
lists the draw's segments for the sample, written each sitting where they
differ (`contig`, `start`, `end`, `tile_start`, `sampling_stratum`,
`in_tiles`, `in_booster`, `inclusion_probability`, `in_frame`):

- the **domain**: the draw's `inclusion.tsv` rows -- its sampled cells, a
  cell being a drawn tile's (or a booster's) bases in one sampling stratum,
  inside the frame -- each with its stratum, how it was drawn and its
  inclusion probability π. With calling regions (`regions.calling`), the
  rows are clipped to them (a chromosome's pilot reads the genome-wide draws
  there), each piece keeping its cell's π, stratum and tile;
- the **browse** segments: the drawn tiles' bases outside the domain and
  inside the sample's confident BED (and the calling regions, when given),
  one segment per tile (`in_frame` false, no stratum, no π). Their calls are
  listed; they belong to no estimate.

A record belongs to the segment holding its position, the VCF's `POS` (base
`POS - 1`). What a draw estimates is therefore over **the records whose `POS`
base lies in the domain** -- for an indel, its anchor base, the base before
the event: a deletion that starts in one cell and runs into the next counts
in the first only, so the counts of cells add up; one whose anchor base is
in a browse segment, or outside every segment, counts nowhere, even where
it runs into the domain. hap.py writes a truth record and the query record
it matched on one line when they share a position and on two otherwise
(alleles normalized differently, an MNP against its SNPs), and the two lines
may fall in adjacent cells: each side counts in its own cell, so a sum over
cells is exact, while a single cell's TP may have its truth and its call on
either side of a boundary.

**When the draw set is checked.** Once per invocation that builds tier 2
(one that builds the accuracy or the quality tables without `--skip-detail`),
before any work, hap.py included:

- every file the draw set pins -- each draw's tile BED, booster cell BEDs and
  inclusion table, the `.fai`, the frame and exclude BEDs and the
  stratification set file -- present and unchanged
  (`REGION_DRAW_SET_FILE_MISSING`, `REGION_DRAW_SET_CHECKSUM_MISMATCH`);
- the `.fai` it was drawn on is the dataset reference's
  (`DETAIL_REFERENCE_MISMATCH`);
- its grid and frame, rebuilt from the pinned inputs, are as it records them
  (`DETAIL_DRAW_SET_INCONSISTENT`: the contig list, the tiles, the frame
  bases and the eligible tiles), and each draw's tile BED holds as many tiles
  as recorded, each a whole tile of the grid with at least `min_frame_bp` of
  frame (`DETAIL_TILE_NOT_ELIGIBLE`). The permutation is not drawn again
  here; `build_region_sample.py verify` does that;
- each inclusion table (`DETAIL_INCLUSION_INVALID`) has its columns and
  values of their types (flags `true` or `false`), as many rows as recorded,
  sorted and disjoint; each row lies inside the frame and inside its tile,
  names one of the draw set's sampling strata (`rest` included), has
  `0 < π <= 1`, and was drawn through its tile, a booster or both, its
  `in_tiles` saying whether its tile is a drawn one; every drawn tile's
  frame bases are covered whole by its `in_tiles` rows; and every cell drawn
  by a booster alone lies in an eligible tile;
- the frame (inside the calling regions, with them) lies inside every
  sample's confident BED (`DETAIL_FRAME_OUTSIDE_CONFIDENT`, naming each
  sample's uncovered bases and first intervals): hap.py counts only there, so
  a cell outside it would be estimated from counts hap.py never made. Draw a
  draw set of its own over a frame inside every sample's confident BED:
  `build_region_sample.py grid` intersects every `--frame-bed` (and
  `--frame-interval`) it is given, so give it each sample's confident BED
  beside the frame ([input_preparation.md](input_preparation.md#sampling-detail-regions)).
  No command writes the intersected frame as a BED of its own.

**hap.py's outputs, as tier 2 needs them.** Tier 2 reads every run's hap.py
output VCF, `<prefix>.vcf.gz`, with its `.tbi`: **keep both** beside each
run's `summary.csv` for as long as tier 2 may be rebuilt, and budget their
size: the VCF holds a line per truth and query record of the run, with
hap.py's annotations (`BS`, `Regions`, and per side `GT`, `BD`, `BK`, `QQ`,
`BI`, `BVT`, `BLT`). No whole-genome one has been measured yet: the synthetic
5M-record VCF measured below, with fewer fields, is 24 MB and its index
1.6 MB, a lower bound; measure one real run before sizing the disk. Every
hap.py run also records the `-f` BED it was
given, `<prefix>.regions.json` (`happy-regions-record-v1`: its path and
sha256, and the sha256 of the `--stratification` TSV, or null): new metadata
beside the outputs, which tier 1 does not read. When the accuracy tables are
built, before any tier-2 work -- before a regions file is written -- every
selected run is refused, all of them named, that has no VCF or no `.tbi`
(`HAPPY_VCF_MISSING`), no readable record of its `-f` BED
(`HAPPY_REGIONS_UNRECORDED`: outputs made before the record existed), or a
record of another BED than the sample's confident BED now
(`HAPPY_REGIONS_MISMATCH`): a cell's counts are hap.py's only if hap.py
evaluated inside the BED the frame was checked against. The remedy is the
same for all three: run hap.py again for them, with `--force` narrowed by
`--sample`, `--caller`, `--coverage` and `--seed`.

`--force` over the whole matrix is refused with a draw set
(`HAPPY_FORCE_WITH_DETAIL_REFUSED`). Its cost is the reason: it would run
hap.py again over every run -- days on a whole-genome study -- for nothing
tier 2 needs, since a run whose hap.py outputs change has its tier-2 caches
rebuilt from them anyway. Narrowed with `--sample`, `--caller`, `--coverage`
or `--seed`, or with `--skip-happy` (which runs no hap.py), it is allowed.

**`accuracy_detail.tsv`** (`accuracy-detail-v1`). hap.py's output VCF is read
through each draw's domain with `bcftools query -R`, and each record counted
by the rules that reproduce `summary.csv` (`benchmark.happy_records`): a side
counts when its `BVT` is `SNP` or `INDEL`; truth `BD=TP` is `TRUTH.TP` and
`FN` `TRUTH.FN`; query `TP`, `FP` and `UNK` count in `QUERY.TOTAL`, `FP` in
`QUERY.FP`, `FP` with `BK=am` in `FP.gt`, `UNK` in `QUERY.UNK`; `PASS`
counts a query side only on a line whose FILTER is `PASS` or `.`, and a truth
`TP` on any other line as `TRUTH.FN` (vcfeval carries a matched call's filter
onto the truth's line); a side decided `N` (a hom-ref truth record, say)
counts nowhere. Over a whole VCF these counts are its `summary.csv`, every
column, both types and both filters -- checked on two real hap.py v0.3.12
runs, one with `--stratification`, that `tests/fixtures/happy_records/make_fixture.sh`
regenerates. The table has the columns of `accuracy.tsv` plus
`region_draw`, `scope`, `sampling_stratum`, `domain_cells` and
`domain_bases`, with `region_stratum` the run config's `detail_stratum`. Per
run and draw, it has the rows of two **scopes**, each variant type and
filter, zero counts included:

- `scope` `tile_draw` (`sampling_stratum` `*`): the cells drawn through their
  tile, every stratum's (`in_tiles`). They share the tile draw's π, f0, so
  their plain sums are self-weighting estimates of the frame;
- `scope` `stratum`: each part of the draw set's partition, `rest` included,
  all its cells however drawn. A stratum's cells share its π, so its sums
  are self-weighting estimates of the stratum.

`sampling_stratum` is a part of the draw set's **priority partition** of the
frame (`stratifications.partition_by_priority`), the unit boosters sample;
it is not one of hap.py's strata, and no tier-1 table is its census. No row
adds cells of different π: an estimate over several strata weights each cell
by 1/π, from the cell counts below
([weighted estimates](#weighted-estimates-and-their-intervals)).
`domain_cells` and `domain_bases` are the scope's cells and bases in the
sample's domain.

**The cell counts** (`accuracy-detail-cells-v1`). Per run and draw, hap.py's
counts per cell -- one row per cell, type and filter with a count: the cell's
`contig`, `tile_start` and `sampling_stratum`, `in_tiles`, `in_booster`,
`inclusion_probability`, its bases in the sample's domain (`cell_bases`),
`variant_type`, `filter_mode` and the six counts -- are cached, and published
as the Parquet dataset `detail/<draw set>/accuracy_cells/` in the tables
directory: `d<seed>/<caller>/<sample>/<run id>.parquet`, hard links of the
caches, with its sidecar `accuracy_cells.metadata.json` listing each file
with its `region_draw` (the full label), `caller`, `sample_id`, `run_id`,
`coverage` and `seed`; `accuracy_detail.open_accuracy_cells_dataset` opens
the files asked for, each checked against the sidecar. A cell of the domain
without a row counts zero: every cell, with its bases, is in the draw's
regions file for the sample (its `in_frame` segments, summed per `(contig,
tile_start, sampling_stratum)`). `accuracy_detail.tsv` is the sums of these
files. The estimates below read only these tables-directory artifacts: the
cell files and the regions files, with the draw set's design.

**The per-draw quality rows** (`quality-detail-parquet-v1`). For each run
and draw, the rows of the run's tier-1 quality fragment whose position lies
in the draw's segments for the sample, read through the fragment's per-contig
access (its Parquet row groups, or the TSV), not classified again, with the
segment's annotation added: `region_draw`, `sampling_stratum`, `in_tiles`,
`in_booster`, `inclusion_probability`, `tile_start` and `in_frame`.
`truth_total` stays the fragment's tier-1 total; a draw's truth counts are
in `accuracy_detail.tsv`. Each run's rows of each draw are cached as one
Parquet file, in the fragment's order with its row groups, and the table is
the dataset `detail/<draw set>/quality/d<seed>/<caller>/<sample>/<run id>.parquet`
of those files, hard-linked, in plain directories with the partition values
-- `region_draw` the full label -- as text columns, never hive keys. Its
sidecar, `detail/<draw set>/quality.metadata.json`, lists the files, draw by
draw, in job order within a draw; `quality_detail.open_quality_detail_dataset`
opens the draws, callers and samples asked for, each file checked against
it (`QUALITY_DETAIL_DATASET_MISSING`, `QUALITY_DETAIL_DATASET_INVALID`). The
per-draw table is Parquet whatever `outputs.quality_storage` says: TSV
fragments give the same files byte for byte (17 s a run against 3 s, on the
synthetic run measured below).

**Caches.** A run's tier-2 caches are under its **fragment cache root** --
the directory its tier-1 accuracy and quality fragments are under:
`<results>/coverage_<label>.seed<seed>/` for a downsampled run and for a
coverage-labelled full-coverage arm, and the run's own directory for a
directory-named one (`full_coverage.run_id: directory`) -- at
`<fragment cache root>/detail/<draw set>/d<seed>/<accuracy|quality|estimates>/<sample>/<caller>.<regions sha256, first 12>.parquet`
(the census's under `census/` in place of `d<seed>/`).
The regions' digest in the name keeps apart two run configs that share a
downsampled cell and read one draw through other confident or calling
regions. A cache is rebuilt when its source (the fragment, or hap.py's VCF
and index, by size and mtime), the sha256 of its regions file, its labels,
its schema or the toolkit's cache version change, or with `--force-quality`
(`--force-accuracy`); one task per run reads its fragment or VCF once for
every stale draw, up to `--quality-jobs` at once. A table is not rewritten
when its caches are the ones it was built from and its sidecar records this
run config and results layout; its parameters hold every run's labels --
`run_id`, `caller`, `sample_id`, `coverage`, `seed`, `family_role`,
`replicate` -- so swapping trio roles relabels its rows without rebuilding
a cache. A sitting over an unchanged study builds nothing of tier 2.

**What a run config no longer names.** A sitting that builds tier 2 removes
the tables of every other draw set from `detail/`, and the selected runs'
caches of other draw sets or of draws its draw set no longer has (with
their manifests and any scratch beside them); a sitting of a run config that
names no draw set removes `detail/` and the selected runs' tier-2 caches.
Nothing else is removed: a sitting with `--skip-detail` (or neither table
built) leaves tier 2 as it is, and a cache of a draw that is still named,
read through other regions, stays (it may be another run config's; one no
run config reads is left to remove by hand). Run configs that share a
downsampled cell share its caches, tier 1's and tier 2's alike: two of them
naming different draw sets remove each other's tier-2 caches, which are then
built again.

**Sidecars and the run summary.** The sidecars of `accuracy_detail.tsv` and
both datasets record, beside the layout and the run config, `regions` -- the
confident BED of each sample and the calling regions by sha256; the draw set
(name, path, sha256), its reference, grid, frame and stratification records;
and per draw its tile BED, inclusion table and cell BEDs by sha256, its π,
and each sample's regions file by sha256 -- and `sources`: for every run and
draw, the sha256 of the fragment or hap.py VCF and of the regions it was
built from. The run summary records what each sitting did of tier 2:
`detail: {status: built, draw_set: {name, path, sha256}}`, or
`status: skipped` (`--skip-detail`, or neither table built) with the draw
set's name and path; a run config without a draw set records none.

**Measured** (synthetic, 22 contigs of a human-sized genome, 290k frame
intervals, 5,000 tiles of 10 kb per draw, three draws with two boosted
strata, about 83k inclusion rows and 93k segments a draw): checking the draw
set and writing six regions files, 8.3 s and 350 MB; per run, the quality
rows of the three draws from a 4.5M-row Parquet fragment 3.4 s and 240 MB
(75k rows and 430 KB a draw), and the counts per cell from a 5M-record hap.py
VCF 7.4 s and 220 MB, with bcftools' 130 MB (34k cell rows and 200 KB a
draw); four runs at once take the time of one. 228 runs would take about
40 min of one process and about 600 MB of caches, as many again hard-linked
in the tables directory.

#### Weighted estimates and their intervals

A draw is two independent samples of the frame's cells (a cell: a tile's
bases in one part of the partition): the **tile draw**, n of the N eligible
tiles (f0 = n/N), every cell of a drawn tile included; and per boosted
stratum h a **booster**, n_h of its N_h cells (f_h = n_h/N_h). A cell of h is
in the draw with π_h = 1 − (1 − f0)(1 − f_h). A draw set whose recorded π is
not that of its recorded n, N, n_h and N_h is refused before any estimate
(`ACCURACY_ESTIMATES_DESIGN_MISMATCH`): the weights and the bootstrap's
fractions could not then agree. Per run and draw, the runner writes
`detail/<draw set>/accuracy_detail_estimates.tsv`
(`accuracy-detail-estimates-v1`, `benchmark.detail_estimates`):

- **The estimator.** Each count's total over a domain is Horvitz-Thompson's,
  the sum over the domain's sampled cells of the cell's count divided by its
  π. A cell drawn through its tile and its booster is one cell file row,
  counted once with its union π; a cell of the domain without a row counts
  zero. Rates are ratios of these totals: recall = TP/(TP + FN),
  precision = QUERY.TP/(QUERY.TP + FP) with QUERY.TP = QUERY.TOTAL − FP −
  UNK per cell, F1 their harmonic mean, and genotype concordance
  QUERY.TP/(QUERY.TP + FP.gt). **A rate whose sampled denominator is empty
  is undefined** -- no estimate, no standard error, no interval -- and so is
  an F1 without both rates (both rates 0 give an F1 of 0). The unweighted
  `accuracy_detail.tsv` and `accuracy_detail_census.tsv` keep hap.py's
  convention of 0 for those.
- **The domains.** `sampling_stratum` `*` is the whole frame: every part,
  each weighted by its own 1/π, so a part counts as its population does,
  not as heavily as it was sampled. Each part (`rest` included) has its own
  rows: within a part π is constant, so its rates are exactly the plain
  ratios of `accuracy_detail.tsv`'s `stratum` rows (where those are
  defined), and its totals are those sums divided by π_h; the estimates add
  the intervals. Without boosters, the frame's rates are exactly the
  `tile_draw` row's. With boosters the `tile_draw` row is still unbiased (it
  reads only the tile draw), and pooling every sampled cell without weights
  is not: a synthetic census whose boosted strata miss more is
  underestimated by about 20 standard errors that way
  (`tests/test_detail_estimates.py`).
- **The bootstrap.** Conditioning on the tile draw splits the variance of a
  total exactly into independent parts: the tile draw's, over the drawn
  tiles, each tile's value being Σ_h (1 − f_h) y_th/π_h over its cells; and
  one per booster, over its n_h cells, a cell's value being y/π_h when its
  tile was not drawn and 0 when it was. Each part is a sample without
  replacement, resampled by the rescaled bootstrap of Rao and Wu: per
  replicate, n − 1 of its n units are drawn with replacement, r times each,
  and each unit's value is scaled by 1 + λ(n/(n − 1)·r − 1), with
  λ = √(1 − f) the finite-population correction (√(1 − f0) for the tiles,
  √(1 − f_h) for a booster). So the tiles are resampled as clusters, every
  stratum of a tile together, and each booster's cells within its stratum.
  For a total the replicates' variance is the unbiased variance estimator
  of the design (checked exactly over every design of a small frame); a
  rate's replicate is the ratio of the replicate's totals (a replicate
  whose denominator is empty is left out), and its interval the
  replicates' percentile interval. Replicate weights are never negative, so
  a rate's interval lies in [0, 1]. In `rest` the correction is √(1 − π).
  A single correction √(1 − π_h) per part, as for a one-phase design of
  inclusion π_h, is right in `rest` only; in a boosted stratum it would
  overstate the tile part's variance by up to 1/(1 − f_h).
- **Degenerate parts.** A census part (n_h = N_h, or every tile drawn) has
  no sampling variance: its standard error is exactly 0 and its interval
  the estimate itself. A part of a **single unit** with f < 1 -- one drawn
  tile, or a booster of one cell -- has a variance that cannot be estimated:
  every estimate that part has a value of gets no standard error and no
  interval. The sampler refuses a booster of one cell of several
  (`REGION_SAMPLE_CELLS_INVALID`), and its allocation never proposes one. A
  rate whose events all lie in one unit has replicates that do not vary,
  so a standard error of 0: `nonzero_units` 1 says so.
- **Events and units.** Each row carries `sample_events`, the unweighted
  sampled count of the metric's denominator -- TP + FN for recall,
  QUERY.TP + FP for precision, QUERY.TP + FP.gt for genotype concordance,
  the smaller of recall's and precision's for F1 (both must have events),
  and for a total the sampled count itself -- and `nonzero_units`, the
  resampling units (drawn tiles, and cells drawn by a booster alone) with a
  value the metric reads. `few_events` is true below 20 events
  (`detail_estimates.FEW_EVENTS`, the plan's calibration threshold): a
  percentile interval over a handful of events can undercover.
- **Settings.** `regions.detail_bootstrap`: `replicates` (at least 100;
  default 1,000), `confidence_level` (0.95) and `seed` (0). Each run's
  replicate stream of a draw is seeded with `SeedSequence([seed,
  crc32(region_draw), crc32(run_id), crc32(caller)])`: the same seed and
  numpy give the same table byte for byte, and runs and draws get
  independent streams. Replicates are drawn in chunks, and only the units
  with a count are drawn (the resample counts of k of n units are
  multinomial over k + 1 outcomes), so one draw of one run is held at a
  time, whatever the replicate count.
- **Columns:** `schema_version`, `run_id`, `caller`, `sample_id`,
  `family_role`, `region_stratum` (the `detail_stratum`), `region_draw`,
  `is_primary` (`true` for the draw set's `primary` draw), `coverage`,
  `replicate`, `variant_type`, `filter_mode`, `sampling_stratum` (`*` or a
  part), `metric` (`truth_tp_total`, `query_tp_total`, `fp_total`,
  `fn_total`, `recall`, `precision`, `f1`, `genotype_concordance`),
  `estimate`, `standard_error` (the replicates' SD), `ci_low`, `ci_high`,
  `confidence_level`, `bootstrap_replicates`, `sample_events`,
  `nonzero_units`, `few_events`, `domain_cells` and `domain_bases` (the
  domain's sampled cells and bases in the sample's regions) and
  `population_cells` (the cells of the domain in the frame, N_h or their
  sum). An undefined estimate leaves its value and interval empty.

**Same name, different meaning.** `truth_tp_total`, `query_tp_total`,
`fp_total` and `fn_total` here are estimated *population* totals over the
frame or a part, about 1/π times the sampled counts that `accuracy_detail.tsv`
calls `truth_tp`, `query_tp`, `fp` and `fn`; the census's `truth_tp` … are the
population's exact counts. `sampling_stratum` is a part of the draw set's
priority partition, not the hap.py stratum of the same id in
`accuracy_by_stratum.tsv` (a part is its stratum less every higher-priority
one, inside the frame). The census table's `frame` scope is every cell of
the frame; a draw's `tile_draw` scope is only the cells drawn through their
tile.

Each run's estimates of each draw are cached beside its cell counts, at
`<fragment cache root>/detail/<draw set>/d<seed>/estimates/<sample>/<caller>.<regions sha256, first 12>.parquet`,
and made again only when the run's cell counts or the draw's regions change
(by size and mtime), or the run's labels, the bootstrap settings, numpy's
version (its streams) or the draw's design (n, N, and each part's π, n_h and
N_h, as the draw set records them), or with `--force-accuracy`; one task per
run and draw, up to `--quality-jobs` at once, each worker spawned with one
thread for BLAS and OpenMP (`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, … set
to 1: a multi-threaded BLAS took eleven cores a worker for no gain). The
runner's own process, which runs the estimates under `--quality-jobs 1`, and
the interval check set the same limits before numpy loads
(`snp_pipeline.thread_limits`); a value already in the environment is kept. A cell
file whose π is not its stratum's in the draw set, or that holds more tiles
or booster cells than the design draws, is refused
(`ACCURACY_ESTIMATES_DESIGN_MISMATCH`). The table's sidecar records, beside
`regions`, the bootstrap settings and method, numpy's version and the
few-events threshold (`estimation`), and every cache's sources: the sha256
of its cell file and regions.

#### The spread between draws

`detail/<draw set>/detail_draw_spread.tsv` (`detail-draw-spread-v1`) sets each
draw's estimate beside the spread of the draw set's: one row per run,
domain, type, filter, metric and draw **with a defined estimate**, in the
draw set's order. Its columns are the estimate's labels and `region_draw`,
`is_primary`, `estimate`, `standard_error`, `ci_low`, `ci_high`,
`ci_half_width` (half the interval's length; percentile intervals need not
be symmetric), `confidence_level`, `sample_events`, `nonzero_units`,
`few_events`, `domain_cells` and `domain_bases` (so it filters without a
join), and, the same on every draw's row, `draws` (how many have a defined
estimate), `draws_mean`, `draws_mean_se` (√(Σ SE_d²)/k: the draws are
independent designs, so their estimates are independent given the
population; empty when a draw has no standard error), `draws_mean_ci_low`
and `draws_mean_ci_high` (its normal interval at the same level),
`draws_sd` (from two draws), `draws_min`, `draws_max`,
`mean_standard_error` (the draws' mean bootstrap standard error) and
`sd_to_mean_se` (their ratio); with a census, `census` (its value of the
metric, undefined where its denominator is empty) and `census_covered`
(`true` when the draw's interval holds it, to the last bits of rounding).
Without a census both are empty.

How to read it: three draws give two degrees of freedom per run and metric,
so one row's `draws_sd` and `sd_to_mean_se` are noisy (an SD from three
draws ranges from 0.3× to 1.5× the true one); judge the intervals pooled
over runs and metrics -- the share of `census_covered` true, or the mean of
`sd_to_mean_se` -- not cell by cell. Runs share cells (one draw serves every
caller and coverage), so pooled checks are not independent. The mean of
the draws is unbiased for a total, and for a rate up to the ratio's O(1/n)
bias; it is slightly less precise than one estimator over the union of the
draws, which this table does not make. **Two callers' estimates are not
independent**: their runs read the same cells, so their estimates are
positively correlated, and √(SE₁² + SE₂²) overstates the error of their
difference; compare callers within one draw, or by the spread of the
difference across draws.

#### The census pseudo-draw

With `regions.detail_census: true`, tier 2 also counts every cell of every
eligible tile of the draw set: what every draw estimates, exactly. Its cells
are rebuilt from the inputs the draw set pins -- the grid and frame
(`region_sampling.rebuild_frame`) and the priority partition, each part's
population checked against the draw set's record
(`DETAIL_DRAW_SET_INCONSISTENT`) -- so **the machine must declare
`stratification_sources.<name>.index`** for the source the draw set's
stratification set names: the same declaration `regions.stratification`
needs when the draw set's strata come from it. They are written once per
draw set and calling regions as `detail/<draw set>/census_regions.parquet`
(`census-regions-v1`: `contig`, `start`, `end`, `tile_start`,
`sampling_stratum`, one segment per part per tile, clipped to
`regions.calling` when given; its metadata records whether it is clipped,
and the calling regions' sha256), and rebuilt only when the draw set or the
calling regions change. Each run's hap.py VCF is streamed through them
(`bcftools query -T`) and counted by the rule of the draws -- each record in
the cell holding its `POS` base, by `happy_records`' rules. bcftools only
prefilters, with `-T` here and `-R` for a draw: in both the record's `POS`
is looked up in the segments, which decides its cell, and a record whose
`POS` is outside every segment -- a deletion starting just before the
frame, say -- counts nowhere, so a draw's cell counts are the census's
counts of the same cells (tested). `-T` streams the file where `-R` jumps
through its index per interval: 1.5 s against 9.9 s over 290k intervals of
a synthetic 5M-record VCF. hap.py is not run again. The counts per cell are
cached per run under the draw key `census`
(`<fragment cache root>/detail/<draw set>/census/accuracy/...`), published as
the dataset `detail/<draw set>/census_cells/census/<caller>/<sample>/<run id>.parquet`
(`accuracy-detail-cells-v1`, every row with `in_tiles` true and π = 1; sidecar
`census_cells.metadata.json`, with the census regions' sha256 and whether
they are clipped; `detail_census.open_census_cells_dataset` and
`census_cells_file` read it back, each file checked:
`CENSUS_CELLS_DATASET_MISSING`, `CENSUS_CELLS_DATASET_INVALID`), and summed
into `detail/<draw set>/accuracy_detail_census.tsv`: the columns of
`accuracy_detail.tsv`, `region_draw` `<draw set>/census`, its `frame` rows
the whole frame and its `stratum` rows each part. It is a table of its own,
and its dataset another, so that no reader of the draws takes it for one.
The spread table then has each metric's census value and whether each
draw's interval covers it; the census table is one of its inputs. The
estimates are built before the census, so a census that fails leaves them
written. A run config that stops asking for it loses its regions, dataset,
table and caches at the next tier-2 sitting.

**Cost** (synthetic genome of the measurements below, regenerated for these
corrections: 4.09M census segments, 1.23M cells): the census regions 26 s
and 1.13 GB once per draw set (21 MB); per run 23 s and 0.86 GB, bcftools
27 MB, and 10 MB of cells (2.4M rows). Each census worker is counted as
1.5 GB against `--max-memory-gb` (`detail_census.CENSUS_WORKER_MEMORY_GB`;
a request beyond the budget is refused). 228 runs: about 90 min of one
process, about 6 min over 16 workers (24 GB), and 2.3 GB of caches,
hard-linked into the tables directory. The real strata (their segment and
cell counts) must be measured again before sizing a whole-genome sitting.

#### Checking interval coverage offline

`python -m snp_pipeline.benchmark.detail_interval_check` redraws a draw
set's design many times from one run's census -- the first n tiles of each
design seed's tile permutation and the first n_h cells of each booster's, by
the sampler's own streams, so a draw set's own seed gives that draw's cells
and π exactly -- estimates each design as the runner estimates a draw, and
reports per domain, type, filter and metric how often the interval covers
the census value (`ci_coverage`), with its binomial standard error
(`ci_coverage_se`):

```bash
uv run python -m snp_pipeline.benchmark.detail_interval_check \
  --draw-set config/region_draws/<draw set>.yaml \
  --detail-dir <tables>/detail/<draw set> \
  --caller <caller> --run-id <run id> \
  --draws 400 --first-seed 100000 \
  --metric recall --metric precision --output <check>.tsv
```

Its rows (`detail-interval-check-v1`) carry the run's labels (`run_id`,
`caller`, `sample_id`, `coverage`, `seed`), the `draw_set`, the `design`
(`tiles=<n>;<stratum>=<n_h>;…`), `confidence_level` and
`bootstrap_replicates`, then `sampling_stratum`, `variant_type`,
`filter_mode`, `metric`, `census`, `draws`, `covered`, `ci_coverage`,
`ci_coverage_se`, `mean_estimate` and `mean_ci_half_width`; an undefined
estimate or census value is not counted. The file is written whole or not
at all, with a sidecar (`<check>.tsv.metadata.json`) recording its inputs by
sha256, the design seeds, the bootstrap settings, numpy's version and where
the settings came from. The bootstrap settings are the estimates table's
(its sidecar's `estimation`), or with `--run-config` the run config's
`regions.detail_bootstrap`: never defaults of the check's own (without
either, `DETAIL_INTERVAL_CHECK_INVALID`); `--replicates`,
`--confidence-level` and `--bootstrap-seed` override them, recorded as
overrides. Each design's replicates are seeded with
`SeedSequence([bootstrap seed, design seed])`, not the runner's stream: a
draw set's own seed reproduces its draw's cells and π, not the interval
the runner wrote for it. Seeds far from the draw set's keep the designs
independent of its draws.

The census must be the population the draw set's designs are drawn from
(`DETAIL_INTERVAL_CHECK_INVALID`): one clipped to calling regions is
refused, as its regions' metadata records, and so is one whose parts'
cells and bases, or eligible tiles, are not the draw set's record. A
chromosome's pilot that clips the genome-wide draw set to its calling
regions checks its intervals against a pilot draw set drawn over that
chromosome itself, whose census is unclipped. A draw set sized by
`--target-bp` (a random n) and a booster larger than its stratum are refused
too (`DETAIL_INTERVAL_CHECK_DESIGN_INVALID`). About 3 s a design at 1,000
replicates and 1.7 GB on the synthetic genome below (one thread), so 400
designs of one run take about 20 minutes. On a synthetic census
(`tests/test_detail_estimates.py`), the 95 % intervals of 200 designs at 200
replicates covered it in 93.5 % of the checks of recall, precision and the
FN total on average (frame and three parts; 91-95.5 % each), and 80 %
intervals of 150 designs in 79.2 % (75-84 %).

#### Caveats and measurements

**Caveats.** The intervals are for sampling error over the frame, not for
the caller's run-to-run variation (coverage seeds) or for generalizing
beyond the samples. They rest on the design the draw set records; a draw
set sized by `--target-bp` has a random n, and its π is approximate
(O(1/N)). Percentile intervals need many units: over the toolkit's toy
study, whose draws hold 6 tiles and 3 booster cells, they cover the census
in only 58-80 % of comparisons; a rate near 0 or 1 with few events in a
domain can undercover too. Filter on `few_events`, and check them against a
census.

**Measured** (synthetic, regenerated for these corrections: 22 contigs of
human size, 290k frame intervals, three draws of 5,000 × 10 kb tiles of
278k eligible, four boosted strata of 7,500, 45,000, 10,000 and 10,000
cells over 2.28M strata intervals, about 143k counted cell rows a draw; a
5M-record hap.py VCF): per run and draw, the estimates at 1,000 replicates
take 3.0 s and 300 MB (1.05 s at 200), 192 rows and 12 KB, at one thread (a
multi-threaded BLAS gave the same wall time on eleven to sixteen cores); four
estimates on two workers ran at 0.99 CPUs a worker. 228 runs × 3 draws:
about 35 min of one process, about 2 min over 16 workers.

The dashboards do not read the tier-2 tables yet.

### A run that is not a coverage sweep

The same runner benchmarks a run called once, such as a trio called over one
shared BED: give it a run config of its own with no `downsampled` block,
`full_coverage.run_directory` naming the run's directory, and
`full_coverage.run_id: directory`. Its rows then carry the directory's name as
their run id. Give the Mendelian tables of the same run that name too
(`build_mendelian_table.py --run-id <run directory name>`, which takes whatever
it is given): matching run ids are how the trio summary's Pareto pairs the
two. Its fragments, truth and query
caches are its own. Point its `tables_directory` at `<run_directory>/tables`,
where the trio summary looks for it ([trio_summary.md](trio_summary.md)).

## An accuracy table from a hand-written matrix

`run_coverage_benchmarks.py` writes its own matrix. To collect hap.py
summaries produced some other way, list them in a matrix like
[`config/benchmark_matrix.example.yaml`](../config/benchmark_matrix.example.yaml)
(summary path, caller, run id, sample, family role, region stratum, coverage,
replicate, filters) and build the table:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_accuracy_table.py \
  --matrix config/benchmark_matrix.local.yaml \
  --output results/<analysis>/accuracy.tsv
```

Write it somewhere of its own: aimed at the runner's tables directory it
would replace the runner's `accuracy.tsv` and leave its sidecar stale. This
table records no results layout (it writes no sidecar), so the readers that
need one -- the dashboards, the caller-version comparison, the false-negative
builder, the INDEL error trace -- cannot use it.

`python -m snp_pipeline.benchmark.happy` converts one hap.py summary the same
way.

## False negatives, run manifest, runtime

The SNPs of the truth each caller missed, for small calibration datasets
(the per-sample dashboard reads
`<results>/trio_benchmark/tables/false_negative_snps.tsv` whole, so at genome
scale the table is a download, not a page: the per-cell Parquet and the
per-draw listings are plan 4.6's, and the page's limits are the dashboard
audit's):

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_false_negative_snps.py
```

`--filter-mode` is `PASS` (default) or `ALL`; it selects the accuracy rows,
but the query calls are read from the PASS-only query caches either way, so
`ALL` lists the same misses as `PASS`. The builder finds the runs under
the machine configuration's results root (`--config` names another
configuration, `--results-root` another root), and without `--accuracy` or
`--output` reads and writes `<results>/trio_benchmark/tables/`. A run's BCF
that is missing is refused (`FALSE_NEGATIVE_BCF_MISSING`), and so, before any
is read, is one without its index, `.csi` or `.tbi`
(`FALSE_NEGATIVE_BCF_INDEX_MISSING`; the analysis caches carry their `.csi`).

It holds no run whole (plan P3.5). The rows are made a block of runs at a
time -- the runs of one sample, coverage, replicate, caller and filter mode
-- each block's contigs by name, every analysis BCF read a contig at a time
through its index (`bcftools view -r`, up to 1,000 contigs a call, so an
assembly of many scaffolds is a few calls, not one per scaffold). Memory per
process -- the builder's, and each of the `--jobs N` workers' -- is one
contig of a truth, one run's SNPs on it and the block's rows on it: the
largest contig's, whatever the number of runs.

Each block is kept as a fragment, `<table stem>_parts/block-<digest>.tsv`,
with a dependency manifest beside it (its BCFs and their indexes by path,
size and modification time, its runs' labels, bcftools' version). A later
build makes again only the blocks whose manifest no longer matches -- a run
added, removed or re-called -- counting only their truths, and rewrites the
table (the header and every fragment, in block order; `<table>.metadata.json`
records them) only when a fragment changed; fragments of blocks no longer
listed are removed. The fragments take about as much disk as the table.
Workers write their blocks' fragments beside them and rename them in place,
so at most one partial fragment per worker exists at a time; the table
replaces the old one only once complete, and a failed build leaves the old
table and the fragments it finished. A lock beside the table
(`FALSE_NEGATIVE_OUTPUT_BUSY`) keeps two builds apart; under it, what a
killed build left is removed. Before writing, the space is checked
(`FALSE_NEGATIVE_SPACE`): for the stale fragments an upper bound of 200
bytes for every truth SNP of each of their runs, then the table's size.

Measured on synthetic whole-genome BCFs (three runs of 4.4M-record callers
against a 4.4M-record truth, 2.1M rows, a 235 MB table): 120 s and 0.25 GB
with one process, 48 s with `--jobs 3` (0.25 GB per worker); then 47 s when
one run's BCF changed (its block alone made again), and under a second when
nothing did. Reading every BCF whole took 8.6 GB for four such BCFs and grows
by ~2 GB per BCF. A row is ~110 bytes, one per missed truth SNP of each run,
so at 228 whole-genome runs the table is a few GB at 30x and up to tens of
GB at low coverage, its fragments as much again: budget it from the first
real runs. Its bytes are those of the builder that held every BCF
(`tests/test_false_negative_snps_golden.py`).

A consolidated manifest of every managed run bundle -- status, inputs,
outputs, provenance, resource summary -- linking the canonical tables, and
the runtime and size table built from it:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_run_manifest.py \
  --output results/trio_benchmark/run_manifest.json
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_runtime_table.py \
  --manifest results/trio_benchmark/run_manifest.json \
  --output results/trio_benchmark/tables/runtime.tsv
```

`build_run_manifest.py` walks the machine configuration's results root
(`roots.results`). The configuration is `<project root>/config/machine.local.yaml`
(or `SNP_PIPELINE_CONFIG`), whatever the working directory; `--config` names
another, and `--results-dir`, relative to `--project-root`, another root
(without `--config`, no configuration is read). The results root may itself be
a link to a data disk. Below it a symlinked directory is followed only when its
real target lies under the results root's real path or under one of the
configuration's `container.data_mounts` roots; any other link is not followed,
is listed in the manifest's `skipped_links` (`path`, `target`) and draws a
`WARNING` on stderr. Each real directory is entered once, so a link back up
the tree does not loop, and a run reached by several paths keeps the one with
no link below the results root, else the lexically first. Directories named
`intermediate`, `analysis_cache` or `cache` (caller intermediates and query
and truth caches: large, never a run bundle) are not entered. A run's
experiment is the first directory of its path under that root
(`repeatability/<experiment>` under `repeatability/`), and every path is
recorded as it is reached from the study: relative to it when that path lies
inside it, through a link or not, absolute otherwise. Without `--output` the
manifest is written to `<results root>/trio_benchmark/run_manifest.json`, and
its canonical tables are those of `<results root>/trio_benchmark/tables/`.

To have `run_manifest.json` list `runtime.tsv` among its canonical tables, run
`build_run_manifest.py` once more after the runtime table. Its `samples` and
each run's `family_role` are the GIAB Ashkenazi trio's unless
`--child-sample-id`, `--father-sample-id` and `--mother-sample-id` name
another trio; a run of a sample outside the trio has no `family_role`.

## The exact-allele quality table by hand

`run_coverage_benchmarks.py` builds `quality.tsv`. For one cell outside it,
through the same streaming builder (each VCF normalized to an indexed BCF in
a scratch directory beside the output, each caller's calls classified a
contig at a time, the table the merge of the callers' fragments in the order
given):

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_quality_table.py \
  --truth-vcf source/giab/<sample>_truth.vcf.gz \
  --query freebayes=results/<run>/freebayes/<sample>/raw.vcf.gz \
  --query gatk=results/<run>/gatk/<sample>/raw.vcf.gz \
  --reference-fasta source/genomes/<reference>.fa \
  --regions-bed source/giab/<sample>_confident.bed \
  --output results/<run>/quality.tsv \
  --run-id <run> --sample-id <sample> --coverage <coverage>
```

This analysis is reported separately from hap.py on purpose: it tests
`CHROM/POS/REF/ALT` concordance after biallelic splitting and
left-normalization, not haplotype or genotype equivalence.

## hap.py integration test

The toolkit's real-hap.py test is opt-in because it needs a hap.py install.
From the toolkit:

```bash
HAPPY_BIN=/path/to/hap.py/bin/hap.py uv run --extra dev pytest tests/test_happy_integration.py
```
