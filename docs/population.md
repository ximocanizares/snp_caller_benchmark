# Population (cohort) benchmark

One cohort of samples is called jointly by every population caller over one
region set, then compared without an absolute truth: with each sample's
reference-callset genotypes (for 1000 Genomes samples, the project's own
callset) and across callers. The `pop_*` modules are this machinery.

## Order of the steps

1. The run config and the sample table (below), and the inputs they name:
   per-sample regional alignments and reference-callset VCFs
   ([input_preparation.md](input_preparation.md#1000-genomes-cohort-inputs)),
   the reference, the BED, and for join_per_sample the repeat catalog
   ([callers.md](callers.md#the-repeat-catalog)).
2. Validate the inputs.
3. Run each population caller.
4. Build the reference callset and its tables.
5. Compare each caller with the reference; where each sample's `truth_vcf`
   is an absolute truth, also sample by sample with hap.py
   ([Per-sample comparison with hap.py](#per-sample-comparison-with-happy)).
6. Summarize the comparisons.
7. Build the population-structure tables, once per allele universe.
8. Optionally: the CNV context; the block-decomposition audit, for VCFs that
   predate atomization; the microsatellites -- HipSTR over the cohort and the
   SSR length genotypes of the truth and every caller
   ([Microsatellites](#microsatellites-hipstr-and-the-ssr-length-genotypes)).
9. Build the bundle, then serve the dashboard ([dashboards.md](dashboards.md)).

Every stage but the block-decomposition audit takes the run config with
`--config` and writes under its `outputs.root`; the audit takes its inputs and
its required `--output-dir` explicitly. The caller runners run on the host,
from the study root: they hand each *caller* stage to a wrapper that execs it
into the development container (DeepVariant alone is started with `podman
run` of its own image), and record which container image and caller version
ran -- for join_per_sample, the commit the image's `pvc` was compiled from. Everything else a runner does runs with the **host's** tools:
input validation (`samtools view -H`), concatenating, reordering and indexing
the partitions, output validation (bcftools, tabix) and the canonical
normalization. So the host needs samtools, bcftools and tabix on its `PATH`.
The table builders are shown in the container.

## The run config

`config/population_benchmark.example.yaml` documents every key a stage reads:
which are required and the default of the rest. A study copies it into its own
`config/` and pins it.

The run config lives in the study's `config/` directory, and that is part of
the contract: its relative paths -- the reference, the BED, the sample table,
`outputs.root` -- resolve against the config's grandparent, the study root. A
config anywhere else, a nested `config/<subdirectory>/` included, is refused
(`IBS_CONFIG_LOCATION_INVALID`). The path as given decides, not a symlink's
target: a link in `<study>/config/` to a file kept elsewhere belongs to that
study, and a link to another study's `config/` is refused, naming both
(`IBS_CONFIG_OTHER_STUDY`). `outputs.root` is required: every stage writes
under it (`callers/<caller>/`, `truth/`, `comparisons/`, `tables/`,
`population_structure/`, `cnv_context/`, the bundle), and none falls back to a
directory of its own.

The population stages take their paths from the run config, not from the
machine configuration.

### Accepted FILTER values

Every reading of a caller's call keeps only records whose FILTER is `PASS` or
`.`: the canonical normalization the comparisons read, the hap.py comparison
and the SSR length genotypes. `comparison.accepted_filters` names, per
canonical caller label, other FILTER values whose records those readings keep
as well. It is optional and empty by default:

```yaml
comparison:
  accepted_filters:
    deepvariant_glnexus: [MONOALLELIC]
```

It is meant for a filter that says how a record is written, not how good the
call is. GLnexus, which merges DeepVariant's per-sample calls, writes one ALT of
a region whose overlapping alleles it could not merge into non-overlapping
multiallelic records as a record of its own with FILTER `MONOALLELIC`; the
call in it can be right (the same deletion another caller calls `PASS`). In
such a record the samples whose genotype GLnexus wrote in the neighbouring
records are `./.`, which are not calls those samples left out: the hap.py
comparison gives the record to hap.py but writes no no-call row for it, and the
SSR length genotypes leave such a `./.` out rather than read the locus as a
no-call (below). A `./.` in a record whose FILTER is `PASS` or `.` is a
no-call as before.

Each key must be a canonical caller label (`freebayes`, `gatk_<...>`,
`deepvariant_glnexus`, `join_per_sample`) and each value a list of distinct
FILTER IDs -- letters, digits and `_ . + -`, without spaces, commas or
semicolons -- other than `PASS` and `.`, which are always kept. Any other value
is refused when the config is loaded (`IBS_ACCEPTED_FILTERS_INVALID`). The
truth is always read with `PASS` and `.` alone. A record is kept, as bcftools'
`view -f` keeps it, when any of its FILTER IDs is accepted; the SSR length
genotypes require its whole FILTER to be one accepted value. Where it is read:

| Reading | Recorded in |
| --- | --- |
| the canonical normalization of a caller run (each runner, and `renormalize_pop_caller_run.py`) | the run manifest's `normalization` block: `filter` (`PASS,.,MONOALLELIC`) and `accepted_filters` |
| the hap.py comparison | `happy_manifest.json`: `pass_filters` and `accepted_filters` |
| the SSR length genotypes | `ssr_manifest.json`: `accepted_filters`, per caller |

The normalization's reuse fingerprint includes the filter, so a change to the
list normalizes the run again. The comparison summary reports an accepted
record's alleles under `filter_category` `FILTERED`.

Each reading looks the list up by a canonical caller label: a runner and
`renormalize_pop_caller_run.py` by the caller's own, the hap.py comparison by
its `--caller`, which must be one. The SSR length genotypes read a caller by the
directory its `--caller` names under `callers/`, which may hold a call under a
label of its own -- one caller's call with its sample names rotated, say, with
a minimal run manifest a study writes. Such a manifest names the canonical
caller the call is of in `canonical_caller`, and the call is read with that
caller's accepted values:

```json
{
  "dry_run": false,
  "caller": "control-intercambio-deepvariant_glnexus",
  "canonical_caller": "deepvariant_glnexus",
  "outputs": {"raw_vcf": "<path from the study root>/raw.vcf.gz"}
}
```

Without `canonical_caller` the list is looked up by the label itself, which
finds none for a label that is not canonical. A `canonical_caller` that is not
a canonical caller label is refused (`SSR_CANONICAL_CALLER_INVALID`); a
HipSTR run, whose label is not one, names none. `ssr_manifest.json` records
it under the call's `inputs` entry (`caller_vcf:<label>`). The keys of
`comparison.accepted_filters` stay canonical labels.

### The sample table

`inputs.sample_table` names a tab-separated file with a header row and one row
per sample; [`config/population_samples.example.tsv`](../config/population_samples.example.tsv)
is an example. Rows keep their order: it is the sample-column order every
multisample VCF is checked against. Paths resolve as the run config's do. No
toolkit stage writes this table: the study builds it from its own inputs.

| Column | Required | Meaning |
|---|---|---|
| `sample_id` | yes | Unique. Must equal the `SM` of every read group of `bam`, and the single sample column of `truth_vcf`. |
| `population` | yes | Population label (e.g. `IBS`). Recorded; no stage filters on it. |
| `bam` | yes | The sample's alignment (BAM or CRAM) over the run's regions, with read-group IDs unique across the cohort. |
| `bam_index` | yes | Its index (`.bai` or `.crai`). |
| `truth_vcf` | yes | The sample's reference-callset genotypes (bgzipped VCF, one sample column) the callers are compared with; its header must declare every BED contig. |
| `truth_vcf_index` | yes | Its tabix index. |
| `sex` | no | Recorded; an empty value is accepted. |
| `superpopulation` | no | Recorded (e.g. `EUR`). |
| `batch` | no | Recorded: a free label for the sample's batch. |
| `source_alignment` | no | Recorded: the whole-genome alignment `bam` was cut from, for provenance. |

The required columns must be present and non-empty in every row, and each
file must exist unless a stage is asked not to validate files. Other columns
are ignored.

## Validate the inputs

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/validate_population_inputs.py \
  --config config/<population>.yaml --validate-contigs --validate-truth-genotypes
```

It checks the run config and the sample table, every file, and with the two
flags the contigs of the reference, BED, alignments and VCFs and the truth
genotypes. Each runner validates its inputs too unless given
`--skip-input-validation`.

## Run the callers

From the study root, on the host, with the development container up:

```bash
uv run python ../snp_caller_benchmark/scripts/run_pop_freebayes_population.py --config config/<population>.yaml
uv run python ../snp_caller_benchmark/scripts/run_pop_gatk_population.py --config config/<population>.yaml
uv run python ../snp_caller_benchmark/scripts/run_pop_deepvariant_glnexus_population.py --config config/<population>.yaml
uv run python ../snp_caller_benchmark/scripts/run_pop_join_per_sample_population.py --config config/<population>.yaml
```

Each reads only its own `callers.<key>` block and the `runtime` budget, and
writes `<outputs.root>/callers/<label>/`: the stages' outputs, `raw.vcf.gz`,
`normalized.vcf.gz`, a `run_manifest.json` with its fingerprint sidecar, and
runtime records. The labels are `freebayes`, `gatk_<joint calling>_<strategy>`
(e.g. `gatk_combinegvcfs_by_chrom`), `deepvariant_glnexus` and
`join_per_sample`. Every caller stage is fingerprinted: a rerun reuses a
stage whose inputs and parameters are unchanged and reruns one whose are not;
`--force` reruns everything. What follows the caller stages is not reused the
same way: freebayes, GATK and DeepVariant + GLnexus concatenate the partitions
and normalize again on every run that is not a dry run, while join_per_sample
reuses them when its last stage was reused. `--output-dir` overrides the run directory.

Each runner holds `<outputs.root>/.caller_execution.lock` from before it
measures its caller until its manifest is written: run configs with different
`outputs.root` -- one per cohort or scenario -- call at once, and a second run
on the same `outputs.root` says it is waiting and starts when the first ends.
An `outputs.root` of `results` shares the lock managed GIAB runs take
([callers.md](callers.md#one-managed-run)).

Each caller stage records two memory figures, measured where its work runs:
the development container a wrapper execs freebayes, GATK, pvc and GLnexus
into, or the container `run_deepvariant.sh` starts for DeepVariant (followed
through the `deepvariant.cid` it writes).

| Field | `runtime.tsv` column | What it is |
| --- | --- | --- |
| `max_rss_mb` | `peak_rss_mb` | the **caller's memory**: the larger of the peak resident memory of the largest program the stage ran (`memory_ru_maxrss_mb`, exact however short the stage) and the most anonymous memory (`anon` in the cgroup's `memory.stat`, no file cache) the container held at a sample taken at least every second (`memory_anon_sampled_mb`; at least two samples), which adds up programs running at once. `memory_source` says which: `ru_maxrss`, `ru_maxrss_upper_bound` or `cgroup_anon_sampled` |
| `memory_ceiling_mb` | `memory_ceiling_mb` | the **ceiling**: the cgroup's exact peak (`memory.peak`), file cache included. In the development container the file cache earlier stages left is reclaimed (`memory.reclaim`) and the peak reset before the stage, which needs Linux 6.12 or later (source `container_cgroup_memory_peak`; `container_cgroup_memory_peak_with_prior_cache` when the cache could not be reclaimed). DeepVariant's container is new and gone when the stage ends, so its peak is the last read while it ran (`container_cgroup_memory_peak_sampled`) |

The peak resident memory is measured inside the container by GNU time
(`/usr/bin/time -a -f %M`), which each wrapper runs its tool under when the
stage sets `SNP_PIPELINE_MEMORY_REPORT`; the report lands beside the stage's
logs as `<stage>.memory`, one line in KiB per command (pvc's `run-pipeline`
and `cohort-fit` modes run two, and the larger counts). DeepVariant's image
has no GNU time: `snp_pipeline.measure_command` is mounted into it and run
with its python3, and its report, in DeepVariant's output directory, states
the wrapper's own peak, which a program started from Python inherits until
it execs: a figure not above it is only an upper bound
(`ru_maxrss_upper_bound`). Both need an image built with them.

A reset of `memory.peak`, through any descriptor, moves the peak every other
descriptor reads down to the usage of that moment (Linux 6.18): a stage
whose peak has passed loses it when another stage in the same container
resets. So a stage run beside others in one container -- a runner's parallel
jobs (`pileup_parallelism.jobs`, `partitioning.jobs` above 1) -- reads
neither the container's anonymous memory nor its ceiling, and resets and
reclaims nothing: its caller memory is its program's own peak, and its
ceiling `not_measured`, with that reason. A ceiling read below a usage
(`memory.current`) sampled during the stage -- which only such a reset, from
a run the stage cannot see (another cohort in the same container), can cause
-- is `not_measured` too ("reset by a concurrent stage"); a stage too short
to be sampled cannot tell. The ceiling can be a few MiB below the caller
memory without any reset: a resident set counts pages of shared files that
another cgroup was charged for. A figure that
cannot be read is `not_measured` with the reason
(`memory_not_measured_reason`, `memory_ceiling_not_measured_reason`), and no
number; so is a run's `observed_parallel_peak_rss_mb` when no stage sampled
its process tree. A stage on the host, or a runner started inside the
development container, records the process tree it runs as.

`--dry-run` plans without calling: it writes a placeholder for every output
and a run manifest that says `dry_run`, which the dashboard skips. It takes
only a run directory that is absent, empty or holds an earlier dry run, and
refuses one that holds a real run; still, run it against a scratch study or an
`--output-dir` of its own, never over results you keep.

### A call with no variants

A caller that runs to the end and finds no variant in the regions writes a
VCF with its header, the cohort's sample columns and no record. That is a
result, not a failure: the runner validates, normalizes and records it like
any other, and its comparison counts every reference allele as
`reference_only` (missed) and nothing as `query_only`.

The output check cannot tell a caller that failed from one that found
nothing; the runner does, before it. A caller stage that exits non-zero
fails its run whatever it left behind, and no run manifest is written.
FreeBayes is the one caller known to fail and still exit 0: when it cannot
load an alignment's index, or the alignments' contigs are not the
reference's, it writes `ERROR(freebayes): Could not SetRegion ...`, a header
and no record. A FreeBayes partition whose stderr holds `ERROR(freebayes)`
therefore fails (`IBS_FREEBAYES_PARTITION_FAILED`, with the line as
`reported_error`); a sound partition leaves its `stderr.log` empty. GATK,
pvc and DeepVariant exit non-zero in those cases.

A VCF cut short after its header reads as an empty call, and bcftools and
tabix accept it with a warning. What tells it apart is the BGZF end-of-file
block bgzip and htslib write last (`IBS_OUTPUT_VCF_TRUNCATED` without it).
It is required of every partition VCF before freebayes, GATK and
DeepVariant + GLnexus concatenate them, of every `truth_vcf` before the
reference merge, and of the final VCF when it has no record (the
concatenated ones are bcftools', which always writes it; join_per_sample's
is pvc's own). The output check also refuses a VCF of zero bytes
(`IBS_OUTPUT_VCF_MISSING`), one without a readable header
(`IBS_OUTPUT_VCF_SAMPLE_READ_FAILED`), with other samples or in another
order (`IBS_OUTPUT_VCF_SAMPLE_ORDER_MISMATCH`), and a compressed stream that
breaks off or is corrupt before its first record (`IBS_OUTPUT_VCF_UNREADABLE`).

## Reference callset and comparisons

From the study root, after the callers:

```bash
CFG=config/<population>.yaml
ROOT=<outputs.root>
TK=../snp_caller_benchmark/scripts
podman exec snp-pipeline-dev uv run python $TK/build_pop_reference_callset.py --config $CFG
podman exec snp-pipeline-dev uv run python $TK/build_pop_reference_tables.py --config $CFG
for caller in freebayes gatk_combinegvcfs_by_chrom deepvariant_glnexus join_per_sample; do
  podman exec snp-pipeline-dev uv run python $TK/build_pop_caller_comparison.py --config $CFG \
    --caller "$caller" \
    --caller-vcf "$ROOT/callers/$caller/normalized.vcf.gz"
done
podman exec snp-pipeline-dev uv run python $TK/build_pop_comparison_summary.py --config $CFG \
  --comparison-dir $ROOT/comparisons/freebayes \
  --comparison-dir $ROOT/comparisons/gatk_combinegvcfs_by_chrom \
  --comparison-dir $ROOT/comparisons/deepvariant_glnexus \
  --comparison-dir $ROOT/comparisons/join_per_sample
podman exec snp-pipeline-dev uv run python $TK/build_population_structure.py --config $CFG \
  --allele-universe union
podman exec snp-pipeline-dev uv run python $TK/build_population_structure.py --config $CFG \
  --allele-universe reference
podman exec snp-pipeline-dev uv run python $TK/build_population_bundle.py --config $CFG
```

| Stage | Writes under `outputs.root` |
| --- | --- |
| `build_pop_reference_callset.py` | `truth/`: the cohort's reference callset from the sample table's `truth_vcf`s, normalized as the callers are (`truth_reference_cohort.normalized.vcf.gz`) |
| `build_pop_reference_tables.py` | `truth/tables/`: `truth_reference_alleles.tsv`, `truth_reference_genotypes.tsv`, `truth_reference_ploidy_quarantine.tsv` |
| `build_pop_caller_comparison.py` | `comparisons/<caller>/`: the caller's alleles and genotypes, allele and genotype concordance, allele frequency, `ploidy_quarantine.tsv`, `comparison_manifest.json` |
| `build_pop_comparison_summary.py` | `tables/`: compact summaries for the dashboard (all of `comparisons/*` without `--comparison-dir`) |
| `build_population_structure.py` | `population_structure/<universe>/`: distance metrics and matrix correlations, over the union of alleles or the reference's |
| `build_population_bundle.py` | `run_manifest.json`, `config/effective_config.yaml`, `tables/runtime.tsv` and `inputs/`; the manifest records the global tables (`tables/sample_accuracy.tsv`, `allele_concordance.tsv`, ...) and Parquet datasets the other stages wrote, with their sizes and fingerprints, but does not write them |

A truth with no variants -- every `truth_vcf` a header and no record, as in a
control scenario -- is a reference callset like any other: it is merged,
normalized and tabulated into tables with their header and no row. Compared
with a call with no variants, every comparison and summary table is a header
and no row; compared with a call that has variants, every allele is
`query_only` and every genotype `reference_allele_absent`. A rate whose
denominator is zero -- `reference_recall` with no reference allele,
`genotype_concordance` with no genotype compared -- is left blank, never 0.
The runners' own input validation (`validate_truth_vcf_genotype_states`,
skipped with `--skip-input-validation`) still requires the 1000 Genomes
genotype states, and so refuses such a truth.

The reference, comparison, summary and structure stages take `--output-dir`
to write elsewhere, `--force` to rebuild and `--dry-run`; the reference
callset, reference tables and caller comparison also take `--bcftools`. The
bundle takes only `--config`, `--output-root` and `--created-at`, and its
`--output-root` is also where it reads `callers/` from.

### One allele on several rows

The canonical normalization atomizes each record and then splits it, so one
record can leave the same allele (`chrom:pos:ref:alt`) on several rows, each
reached by some of the record's ALTs (`INFO/IBS_ATOMIZED_FROM`; the record is
`INFO/IBS_REALIGNED_FROM` when realigning changed it). The reference tables and
the caller comparison merge those rows into one.

When the rows all come from one record, a sample's dosage is the number of
positions of its genotype that carry the allele on any row. bcftools writes
each row with the copies of the ALTs that reach it, each at the position the
copy holds in the source genotype -- phased or not, half called, haploid or of
mixed ploidy (measured with bcftools 1.24) -- so this counts the sample's
copies whose ALT reaches the allele once each, whichever way the rows' ALT sets
relate. It matters because bcftools gives the carriers of several ALTs an atom
of one of them (the defect inside one record that `snp_pipeline.pop_atomize`
describes), and splitting can left-align another atom of one of those ALTs
onto it: freebayes' `ATTT>AATTT,TTT,TTG,AATTG,ATTG` leaves `AT>A` reached by
ALTs {1,2,3} and by {3}, and a `0/3`, `0/1` on both rows, has one copy, not
two; `TTGGGGGGGTTT>TTTGGGGTTT,TTGGGGGAGTTT,TTGGGAGTTT,TTTGGAGTTT` leaves
`TGG>T` reached by {1,4} and {3,4}, and a `0/4` has one copy, a `1/3` two. A
sample missing on every row stays missing.

The ploidy guard, which quarantines a coordinate where a sample's ALT dosage
exceeds its ploidy, reads such rows the same way before it adds anything up,
so a `3/3` there has two copies and its coordinate is kept.

Rows of different records -- two records left-aligned onto one allele -- or
without provenance (any VCF the normalization did not write) cannot be read
together: they are summed only where at most one row gives the sample a copy.
A sample with a copy on two of them may carry one haplotype written twice or
two, and its dosage is not guessed: the whole coordinate is quarantined, under
its own rule (below), and the rest of the callset is written. pvc gives the
plain case: an insertion of one repeat unit that its aligner places just
outside the repeat goes into a complex record next to the repeat's own record
(`chr1:905 AAG>AACAC` and `chr1:908 (AC)x9>(AC)x10`), both normalize to
`chr1:907 G>GAC`, and a sample heterozygous on each, written unphased, is a
copy on each row. The coordinate goes whole, the SNP `G>C` the first record
also gives there included, as a coordinate the ploidy rule removes does. Phase
across records is not read: two records' genotype positions say nothing of
each other even on one `PS`. Until `ibs-decomposed-allele-merge-v4` the merge
raised `IBS_DECOMPOSED_ALLELE_CARRIER_ON_SEVERAL_ROWS` instead and the callset
lost all its tables; the merge still raises it for rows handed to it without
the screen, which neither writer does.

The rule is versioned (`ibs-decomposed-allele-merge-v4`) and in the
fingerprint of every table it writes, the ploidy quarantine included, so a
change rebuilds them.

### The quarantine table

The reference tables and each caller comparison screen the normalized VCF
coordinate by coordinate before writing anything, and remove a coordinate
whole -- every allele at it, from the allele and genotype tables and from
everything built on them -- where one of two rules finds it cannot be
published as written. `truth_reference_ploidy_quarantine.tsv` and each
comparison's `ploidy_quarantine.tsv` (`ibs-ploidy-quarantine-v3`) list them,
one row a coordinate, with the rule in `rule` and its fixed text in `reason`:

| `rule` | When |
| --- | --- |
| `alt_dosage_over_altered_reference_above_observed_ploidy` | a sample's ALT dosage over the alleles that alter one reference base, or insert at one point, exceeds its observed ploidy |
| `copy_of_one_allele_on_rows_not_of_one_source_record` | a sample has a copy of one allele on several rows that cannot be read together (above) |

Which coordinates go and which rule a row names are two decisions. The ploidy
sum counts rows that cannot be read together apart, so it counts twice the
very copy whose duplication is in doubt: a sample `0/1` on two such rows of
`G>GAC` and `0/1` on `G>GACAC` at the same point sums to 3 over 2, yet read as
one haplotype written twice it carries one insertion on each haplotype. Every
coordinate either rule finds goes, as before. A row names the ploidy rule only
where the sum still exceeds the ploidy with each copy a sample has on such rows
counted once (its largest dosage on any of them); otherwise it names the
second rule -- the neighbour the ploidy sum drags out of the same locus
included, such as a SNP on the base a doubted deletion removes.

`violating_samples` lists the samples the rule flagged as `SAMPLE=SUM/PLOIDY`,
the sample's observed ploidy (its widest genotype in the locus) after the
slash. Under the ploidy rule they are the samples whose sum exceeds the ploidy
with those copies counted once, each with that sum: an impossible dosage
however the rows are read (for a coordinate with no such rows, the plain sum,
as before). Under the second rule they are the samples with a copy on several
of the rows, each with the copies those rows would have summed to -- the
dosage the merge would not publish, often just the ploidy (`S1=2/2`) -- and
the samples whose sum exceeds the ploidy only when the rows count apart, each
with that sum (`S1=3/2` above); a sample in both gets the larger.
`max_alt_dosage` is the largest such sum, and `allele_row_count` and
`genotype_row_count` count the coordinate's non-star rows as the normalized VCF
has them -- before any merge -- and those times the samples. A table with no rows still has its
header, and the manifests' `ploidy_quarantine` block keeps `rule` and `reason`
for the ploidy rule and lists both under `rules`, each with its reason and how
many coordinates it removed. A table of version `ibs-ploidy-quarantine-v2`,
written when the second rule failed the callset instead, is not read.

### Per-sample comparison with hap.py

The comparison above normalizes the truth and a call the same way and compares
alleles, so it counts one change written two ways as two errors (the truth an
insertion and a nearby deletion, the call one SNP giving the same haplotype).
Where each sample's `truth_vcf` is an absolute truth -- a simulated cohort --
`run_pop_happy_comparison.py` adds hap.py's comparison of reconstructed
sequences (its vcfeval engine), sample by sample. It replaces nothing: the
comparison above still gives the population-level tables. From the study root,
**on the host** (it starts hap.py's image with podman and splits the call with
the host's bcftools), after the caller ran:

```bash
for caller in freebayes gatk_combinegvcfs_by_chrom deepvariant_glnexus join_per_sample; do
  uv run python ../snp_caller_benchmark/scripts/run_pop_happy_comparison.py \
    --config config/<population>.yaml --caller "$caller"
done
```

`--caller` is a canonical caller label; the call is
`<outputs.root>/callers/<caller>/raw.vcf.gz` unless `--caller-vcf` names
another, and the outputs go to `<outputs.root>/comparisons/<caller>/` unless
`--output-dir` names another. `--bcftools` names the host's bcftools.

It reads `comparison.happy` (see the example config): hap.py's image by
`repository`, `tag`, `digest` and `expected_version`, and `memory_gb` (default
1), each container's `--memory`. Before anything runs it refuses a config
without the block (`IBS_HAPPY_CONFIG_INVALID`), an image whose digest measured
on the host differs (`IBS_HAPPY_IMAGE_DIGEST_MISMATCH`), one whose `rtg
version` is not `expected_version` (`IBS_HAPPY_VERSION_MISMATCH`; hap.py's own
`--version` gives no number), a call without a column for a sample of the
table (`IBS_HAPPY_SAMPLE_MISSING_FROM_CALL`), and a truth that is not one
sample column named as the sample (`IBS_HAPPY_TRUTH_SAMPLE_MISMATCH`).

For each sample of the table, at most `runtime.max_total_threads` at a time:
the call reduced to the sample and to FILTER `PASS`, `.` or one of the caller's
[accepted FILTER values](#accepted-filter-values) (`bcftools view -f
PASS,.[,<accepted>] -s <sample>`, the filter rule of the normalization; hap.py
refuses a VCF of several samples) and to its genotype (`bcftools annotate -x
FORMAT`, every FORMAT field but GT: hap.py compares genotypes alone, and v0.3.12 breaks on AD beside a
star allele, which GATK writes -- it drops the `*`, keeps AD's value for it,
warns "too many AD fields" and writes past its buffer, sometimes aborting), in
a working directory removed when the stage ends (calls and truths in
subdirectories of their own); and
the truth hap.py is given, in the same directory: the sample's `truth_vcf`
without the records in which the sample carries a symbolic allele, of any type
(`<DEL>`, `<INS>`, `<DUP:TANDEM>`, `<INV>`, ...). hap.py evaluates no symbolic
allele -- v0.3.12 rejects a carried `<INS>`, `<DUP:TANDEM>` or `<INV>` as an
invalid allele and decides a carried `<DEL>` `N` -- so leaving them all out
changes no `TP`, `FN` or `FP`, and does not depend on which types one hap.py
accepts. A record that lists a symbolic allele the sample does not carry
(`0|0`, or carried as `*`) is kept, as hap.py reads it. Everything else is
given as it is. hap.py runs as

```text
podman run --rm --network=none --memory=<memory_gb>g --name pop-happy-<random> <volumes> <image@digest>
  /opt/hap.py/bin/hap.py <truth of the sample> <call of the sample> -f <regions.bed> -r <reference.fasta>
  -o <output>/happy/<sample> --engine=vcfeval --engine-vcfeval-template <SDF>
  -l <contigs of regions.bed> --gender=none --threads=1 --no-roc --no-json
```

`-l` lets a truth with no record (a control scenario) be compared, as long as
the call keeps one; `--gender=none` never treats a contig named X as haploid.
A sample with nothing for vcfeval is not given to hap.py: one where, on the
contigs of `regions.bed`, the truth hap.py is given has no record and the
sample's call (split and filtered as above) has no record carrying an allele
other than `REF`, a missing one or `*` -- a control with no variants, whose
call is `0/0` and `./.`. hap.py v0.3.12 reads every truth record of a listed
contig (`0|0`, `.|.` and `*` included, decided `N`) and drops those call
records, so there vcfeval gets no record and fails ("There were no sequence
names in common between the reference and the supplied variant sets"; measured:
a truth of one `0|0` record, or a call of one allele over 1000 bases, still
runs). hap.py would decide nothing on such a sample, so it gets no hap.py row
(its no-call rows are written as for any other sample), and the manifest
records why. The SDF is built once per outputs root with `rtg format` in the same image,
`<outputs.root>/truth/happy_reference.sdf`, and reused while it is complete and
`happy_reference.sdf.fasta.sha256` beside it holds the SHA-256 of
`reference.fasta`; an SDF of another FASTA is built again.

It writes, in the output directory:

| File | What it holds |
| --- | --- |
| `happy_records.tsv` (`pop-happy-records-v1`) and its `.metadata.json` | one row per record of each side of hap.py's annotated VCF (a line with both a `TRUTH` and a `QUERY` gives two rows), then one per call record whose genotype for the sample is missing (`./.`, `.`), which hap.py leaves out, unless the record was kept for an accepted FILTER value (its `./.` are not no-calls): `schema_version`, `caller`, `sample_id`, `side` (`truth` or `query`), `chrom`, `pos`, `ref`, `alt` and `genotype` as hap.py wrote the line (`alt` holds every allele of the line, the other side's included, and `genotype` indexes it; a no-call row has the call's own `REF` and `ALT`), `decision` (hap.py's `BD`: `TP`, `FN`, `FP`, `N`, `UNK`; `no_call` for a missing genotype), `match` (`BK`: `gm`, `am`, `lm`), `superlocus` (`BS`) and `variant_type` (`BVT`), `.` where hap.py gives none |
| `happy_manifest.json` (`pop-happy-manifest-v3`) | the image (pinned and measured digest, image ID, RTG Tools version), every command (per sample `split_commands`, `truth_commands`, `happy_command`, `null` for a sample with nothing for vcfeval, and `happy_not_run`, `null` or the `reason` `nothing_for_vcfeval` with its `explanation`), the SHA-256 of the call, the reference, the regions and each `truth_vcf`, and per sample how many truth records were left out for carrying a symbolic allele (`truth_records_dropped`, by allele), how many carried records hap.py need not evaluate (`truth_records_not_required`, by reason: `allele_longer_than_1000_bases`, `contig_not_in_regions`) and the rows by side and decision |
| `happy/` | hap.py's annotated VCF, its index, `summary.csv` and other files, and its log, per sample hap.py ran on |

The stage fails unless the truth rows decided `TP`, `FN` or `UNK` (a record
outside `regions.bed`) are exactly, by contig and `POS`, the records of the
truth hap.py is given that the sample carries with an allele other than `*`
(`IBS_HAPPY_TRUTH_ROWS_MISMATCH`): hap.py does not preprocess the truth, so a
truth row is one truth record. Not required, as hap.py v0.3.12 does not
evaluate them: a record carried only as `*` (`N`); one with an allele -- `REF`
or any `ALT`, carried or not -- longer than 1000 bases, vcfeval's limit (`N`;
measured: 1000 bases are evaluated, 1001 are not, so gps's explicit structural
variants of 1000 bp, whose allele has 1001 bases with its anchor, are not); and
one on a contig `regions.bed` does not name (no row, `-l`). The manifest counts
the last two. A truth of another sample, cut short or preprocessed fails the
check. The stage also fails if hap.py does
(`IBS_HAPPY_FAILED`, naming its log), and on a VCF it cannot read
(`IBS_HAPPY_VCF_UNREADABLE`) or a record whose `POS` is not a number
(`IBS_HAPPY_RECORD_UNREADABLE`). Nothing is reused: the table, the manifest
and `happy/` are removed when the stage starts and written again, and the
working directory is removed whether the stage succeeds or fails.

### CNV context

The population's CNV regions as interval tables, with the denominator
outside them, for the CNV-context views of the callers. Its input is the
population's variable SV/CNV callset
([input_preparation.md](input_preparation.md#the-populations-variable-svcnv-calls)):

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_pop_cnv_context.py \
  --config config/<population>.yaml \
  --cnv-vcf data/1000_genomes_snv/IBS.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.variable.vcf.gz \
  --evaluable-scope config_regions
```

`--evaluable-scope` is the denominator outside CNVs: `whole_autosomes` for
whole-genome callsets (the default), `config_regions` for a run over a BED,
`custom_bed` with `--evaluable-bed`, or `cnv_only`. `--flank-bp` (default
500) sets the width of the flank strata around each CNV, and with it the
outside-CNV denominator; `--include-non-autosomal` keeps the sex chromosomes.
Outputs go to `<outputs.root>/cnv_context/`: `cnv_intervals.tsv`,
`cnv_intervals.bed.gz` and its index, `cnv_strata_coverage.tsv` and
`cnv_context_manifest.json`.

### Block-decomposition audit

A haplotype caller writes nearby substitutions as one block record, which an
exact-allele comparison counts as `query_only` whether the block describes the
reference callset's variation in another notation or variation that is not
there. The audit decomposes each block, one record at a time, and looks its
atoms up in the reference.

The canonical normalization now atomizes (`bcftools norm -a`, isolated per
record), so a current `normalized.vcf.gz` holds no block records, and the
audit refuses a multiallelic VCF (`IBS_BLOCK_DECOMPOSITION_MULTIALLELIC`), so
it cannot read a raw one either. It applies to normalized VCFs written before
atomization, such as an archived run's; on a current run there is nothing for
it to find. It takes no run config:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_pop_block_decomposition_audit.py \
  --caller freebayes \
  --caller-vcf <archived run>/callers/freebayes/normalized.vcf.gz \
  --truth-alleles <outputs.root>/truth/tables/truth_reference_alleles.tsv \
  --reference-fasta <reference.fa> \
  --output-dir <outputs.root>/diagnostics/block_decomposition/freebayes \
  --ploidy-quarantine-table <outputs.root>/comparisons/freebayes/ploidy_quarantine.tsv
```

It writes `block_decomposition_audit.tsv`, `block_decomposition_atoms.tsv` and
`block_decomposition_manifest.json` into `--output-dir`. It reads the
comparison's `ploidy_quarantine.tsv`, so rebuild it after the comparisons.

## Microsatellites: HipSTR and the SSR length genotypes

Each sample's genotype at each microsatellite (SSR) locus, as the length of
its two alleles, for the truth and for every caller run of the cohort,
compared locus by locus. It applies the toolkit's one length rule
(`snp_pipeline.ssr_genotypes`, the per-sample SSR benchmark's:
[ssr_hipstr.md](ssr_hipstr.md)) to each sample of the cohort: an allele is read
as its events against the reference, and an indel counts for a locus when any
place it can be written overlaps it, so how a VCF wrote it does not matter.

### HipSTR over the cohort

From the study root, on the host (HipSTR runs from its own image with `podman
run`, like DeepVariant), after the catalog exists:

```bash
uv run python ../snp_caller_benchmark/scripts/run_pop_hipstr_population.py --config config/<population>.yaml
```

It reads `callers.hipstr` (the image pinned by digest, every HipSTR option:
see the example config) and `reference.repeat_catalog`, and genotypes every
sample of the table in one HipSTR run (`--bams` in table order). Its loci are
the catalog's own: every row with a trimmed span, whose `trimmed_start` and
`trimmed_end` are **1-based inclusive** and go to HipSTR unchanged. Rows with
no trimmed span, not wholly inside one interval of `regions.bed`, or longer
than `params.max_str_len` are left out and counted in the manifest. Before
running it checks the catalog's contig table against the reference, and reads
every locus back from the reference at HipSTR's coordinates (it must begin
with its motif and have the row's purity), the alignments' read groups (SM is
the sample; LB must be present -- HipSTR refuses a read group without one, and
the runner does not invent it), the image's digest and HipSTR's version. After,
the VCF must hold exactly the table's samples and every record must be one of
the regions given, with INFO START, END and PERIOD equal to its region's. A
VCF with the header and no record is accepted: HipSTR genotyped nothing, and
every locus is counted as not emitted. HipSTR's own VCF is read by
`bcftools sort` without a check of its BGZF end-of-file block, so a VCF cut
short by HipSTR is not told from one HipSTR finished; only HipSTR's exit
status stands between them.

It writes `<outputs.root>/callers/hipstr/`: `hipstr_regions.tsv` (HipSTR's
region file), `catalog_loci.tsv` (the same loci as a loci list, 0-based
half-open, below), `raw.vcf.gz` and its index, `hipstr.log`, `command.sh`, the
stage's logs and `HipSTR.resource_usage.jsonl`, `runtime.tsv` and
`run_manifest.json` (written last, `caller_engine: hipstr`). It holds the
caller-execution lock of `outputs.root` from before it runs HipSTR until the
manifest is written. `--output-dir` overrides the run directory; there is no
dry run and no reuse: each run replaces the last.

HipSTR's memory is measured as the other callers': the caller memory is the
larger of the peak resident memory the image's `/usr/bin/time` reports for
HipSTR and the container's anonymous memory sampled every second; the ceiling
is the container's `memory.peak`, read while it runs
(`container_cgroup_memory_peak_sampled`), as for DeepVariant. Which `time` the
image has is asked first (`/usr/bin/time --version`), because the two give
`%M` in different units. GNU time's is KiB. BusyBox's -- the pinned image's,
1.36.1 -- is the peak multiplied by the page size over 1 KiB (four times the
KiB on 4 KiB pages), so the runner has it write the page size beside it
(`-f "page_scaled_kib %M %Z"`) and converts. With neither, HipSTR runs without
one and its peak resident memory is not measured (`memory_tool` in the
manifest says which was used). The container is started with `--init` and
capped at `runtime.memory_per_job_gb`; if the runner stops while HipSTR runs
(an error, or SIGTERM), it removes the container before it goes.

### The SSR length genotypes

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_pop_ssr_genotypes.py \
  --config config/<population>.yaml --loci <loci list> \
  --caller hipstr --caller freebayes --caller gatk_combinegvcfs_by_chrom \
  --caller deepvariant_glnexus --caller join_per_sample
```

The **loci list** is the study's: a tab-separated file with a header holding
`locus_id`, `chrom`, `start`, `end`, `motif` and `period`, 0-based half-open
(other columns are ignored). Ids and spans are unique, `period` is the motif's
length (1 to 6), and every locus lies wholly inside one interval of
`regions.bed`. `callers/hipstr/catalog_loci.tsv` is one; a study may add loci
of its own (those of a simulated truth, say) or leave some out.

Each `--caller` is a finished run under `<outputs.root>/callers/<caller>/`
whose `run_manifest.json` is not a dry run, and whose `caller` is that label
(a run under a label of its own may name the canonical caller it is of,
`canonical_caller`: see [Accepted FILTER values](#accepted-filter-values)). Its `raw.vcf.gz` (the manifest's
`outputs.raw_vcf`) is read, not its normalized VCF: splitting a multiallelic
record loses which haplotype each allele is on, and the rule reads alleles
against the reference itself. Records whose FILTER is not `PASS`, `.` or one of
the caller's [accepted FILTER values](#accepted-filter-values) contribute
nothing, as in the normalization the comparisons read, and a missing genotype
in a record kept for an accepted value is left out, not read as a no-call; a lone `.`
genotype is a missing one. The truth is each sample's `truth_vcf`. A VCF's
samples are paired by its header, in whatever order, and phased records by
their `PS`. A record in a locus's window whose REF is not the reference's bases stops
the build (`SSR_RECORD_REF_MISMATCH`); one record written twice at a locus
makes it `ambiguous` (`duplicate_records`). A run with
`caller_engine: hipstr` is read as HipSTR's: a HipSTR record answers for the
locus whose span is its region's (1-based START = `start + 1`, END = `end`);
a locus with no such region is a no-call `not_a_hipstr_region`, a region
HipSTR wrote nothing for a no-call `not_emitted`.

#### How a length is read

The rule is `snp_pipeline.ssr_genotypes` (`LENGTH_GENOTYPE_RULE`, version
`ssr-length-genotype-v3`), the same for the truth, every small-variant caller
and HipSTR. **Each copy's length comes from its haplotype**, not from how a VCF
splits or joins its changes into records:

- For each orientation of the phase groups (a split multiallelic record, or
  the phased records of one phase set), each copy is rebuilt from every allele
  it carries in the locus's **window**: the locus and 40 bases on each side,
  widened until it covers whole every record that crosses it, and every record
  whose events can be placed into the locus wherever it is written.
- The copy's sequence is trimmed against the reference and decomposed once:
  one deletion, insertion or one-base substitution, or several events found by
  global alignment whenever both sides remain -- also when they have the same
  length, since such a block can hold an insertion and a deletion. Among
  alignments of equal cost, the one whose gaps fall in the locus's **reach** is
  taken: the locus widened over the bases on each side that continue its
  repeat (a `C` before `ACACAC`, a ninth `G` before a locus of eight), where a
  tract indel can also be placed. So a SNP beside a tract does not push an
  insertion in it out.
- An event counts for the locus when any of its placements (every position at
  which the same indel gives the same haplotype) overlaps it; the copy's
  length difference is the sum of the counted changes.

So the deletion of the C before `GGGGGGG` and `GTGT` inserted at its end, on one
copy, is `+2` whether written as two records, as a block, or as gps writes it;
and a block of the same length holding `+1` in one tract and `-1` in the next
tract is `+1` and `-1`, not a substitution. A deletion of flank bases glued to
a tract that leaves its bases alone still does not count.

The length is that of the copy **read the cheapest way**: the alignment that
decomposes it costs a mismatch 4 and a gap 6 plus 1 per base. If the same copy
carries another indel a few bases from the tract, the two together can be
cheaper as substitutions, and the tract then counts as unchanged in length.
The truth and every call are read the same way, so a call with the truth's
haplotype still gets the truth's length.

Orientations are discarded as before -- two deletions of the same bases on one
copy, or a star allele of the window on a copy without the deletion it stands
for -- and so is one in which two changes of a copy claim the same bases. More
than one remaining genotype is `ambiguous`, with its candidates; without phase,
two changes that give the truth's length only on one copy stay ambiguous. The
phase groups are counted over the window, SNPs included: more than 12 that
differ between their copies make the locus `ambiguous`
(`too_many_unphased_groups`) without candidates. A call that no orientation
rebuilds contradicts itself in the window (a homozygous SNP inside a
heterozygous deletion, say); it is read record by record, as
`ssr-length-genotype-v2` read every call, and the manifest lists it
(`read_as_written`). A HipSTR allele is already a sequence over its window,
and is read through the same decomposition.

No-calls and records written twice are judged on the records whose events
reach the locus as written, as before, and so are `filtered_records` and
`source_records` in the per-sample tables. Elsewhere in the window a record
whose FILTER is not accepted adds nothing, a symbolic allele adds nothing, and
a genotype with a missing allele is not a no-call: the allele it does carry is
used (`.|1` on the deletion of the C, with the insertion, is `+2`). A record of
the window whose genotype is not diploid stops the table
(`SSR_GENOTYPE_NOT_DIPLOID`).

It writes `<outputs.root>/ssr/` (`--output-dir` to write elsewhere):

| File | What it holds |
| --- | --- |
| `ssr_length_genotypes.tsv` | one row per locus and sample for the truth (`caller` = `truth`) and one per locus, sample and caller: `schema_version`, the locus (`locus_id`, `chrom`, `start`, `end`, `motif`, `period`), `sample_id`, `caller`, the length genotype (`status`: `called`, `no_call` or `ambiguous`; `alleles`, the two length differences from the reference tract in bp, smallest first, e.g. `-2,0`, blank unless called; `reason`; `extends_beyond_locus`; `placement_crosses_boundary`) and the comparison with the truth (`exact`, `alleles_matched`, `abs_length_error_bp`, `error_type`), filled only when both are `called` |
| `ssr_manifest.json` (`pop-ssr-manifest-v2`) | the rule and its version, the HipSTR matching, every input with its SHA-256, per caller how many rows had each status and how many were exact, and per caller (and the truth) the `locus_id sample_id` pairs read record by record because the call contradicts itself in the window (`read_as_written`) |

A tract's length is `end - start`: take it from this table, not from a VCF
(`bcftools merge`, for one, trims long alleles).

## Normalizing a caller run again

When the canonical normalization changes and a caller run does not, normalize
the run's own `raw.vcf.gz` again instead of re-running the caller. The
runners cannot do this alone: they normalize only at the end of a run, after
re-checking every caller stage against its fingerprint, and a stage whose
inputs' recorded mtimes no longer match (for example, mtimes that lost their
sub-second part when the files were copied) would be called again.

`renormalize_pop_caller_run.py` does it for one caller, from the study root,
in the container:

```bash
for caller in freebayes gatk_combinegvcfs_by_chrom deepvariant_glnexus join_per_sample; do
  podman exec snp-pipeline-dev uv run python \
    ../snp_caller_benchmark/scripts/renormalize_pop_caller_run.py \
    --config config/<population>.yaml \
    --caller "$caller"
done
```

For each caller it takes the caller execution lock, so it never interleaves
with a caller run. It refuses a run with no `run_manifest.json`, a dry run's
manifest, a manifest naming another caller, one without its fingerprint
sidecar, or one whose outputs are not inside the run directory -- so
`--run-dir` on a copy of a run cannot rewrite the original. It refuses if any
input the run recorded has changed since: same size and the same mtime to the
second, the one difference accepted being a mtime that lost its sub-second
part. It validates the `raw.vcf.gz` the manifest names as the runner did, and
refuses to go on if it cannot name the toolkit commit it runs from, so run it
from a git checkout of `snp_caller_benchmark` (the container's mount of it is
one).

It then normalizes the raw VCF again into a staging directory inside the run,
and in the new manifest replaces only the `normalization` block -- which now
records the toolkit commit, whether its tree was dirty, and the bcftools and
htslib versions -- keeping the block it replaced under
`superseded_normalizations`, with when it was replaced and the toolkit commit
that produced it ("not recorded by the run that wrote it" for a runner's
block). The caller's own sections are left as the run wrote them, the manifest
keeps its `schema_version`, and it is fingerprinted again over the inputs its
sidecar recorded. Only when all of that exists are the VCF, its index, their
fingerprint and the manifest with its sidecar renamed into place, the manifest
last; a failure before then leaves the run exactly as it was. `--run-dir`
overrides the default `<outputs.root>/callers/<caller>`; `--bcftools` names the
binary.

## Rebuild order

Everything built from the normalized VCFs is stale after a caller run or a
renormalization. Rebuild in the order of
[Reference callset and comparisons](#reference-callset-and-comparisons):
reference callset, reference tables, every caller comparison (and its hap.py
comparison), the comparison summary, both population-structure universes, the bundle. The reference
callset is normalized again by the first command on its own, because its
fingerprint names the normalization. The block-decomposition audit, if it is
kept, reads the comparisons' `ploidy_quarantine.tsv` and is rebuilt after
them. The CNV context depends only on the CNV callset, the reference index and
the regions, so a caller run does not make it stale.
