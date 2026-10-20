# Population (cohort) benchmark

One cohort of samples is called jointly by every population caller over one
region set, then compared without an absolute truth: with each sample's
reference-callset genotypes (for 1000 Genomes samples, the project's own
callset) and across callers. The `pop_*` modules are this machinery.

## Order of the steps

1. The run config and the sample table (below), and the inputs they name:
   per-sample regional alignments and reference-callset VCFs
   ([input_preparation.md](input_preparation.md#1000-genomes-cohort-inputs)),
   the reference and the BED.
2. Validate the inputs.
3. Run each population caller.
4. Build the reference callset and its tables.
5. Compare each caller with the reference.
6. Summarize the comparisons.
7. Build the population-structure tables, once per allele universe.
8. Optionally: the CNV context; the block-decomposition audit, for VCFs that
   predate atomization.
9. Build the bundle, then serve the dashboard ([dashboards.md](dashboards.md)).

Every stage but the block-decomposition audit takes the run config with
`--config` and writes under its `outputs.root`; the audit takes its inputs and
its required `--output-dir` explicitly. The caller runners run on the host,
from the study root: they hand each *caller* stage to a wrapper that execs it
into the development container (DeepVariant alone is started with `podman
run` of its own image), and record which container image and pop_var_caller
checkout ran. Everything else a runner does runs with the **host's** tools:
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
uv run python ../snp_caller_benchmark/scripts/run_pop_pop_var_caller_population.py --config config/<population>.yaml
```

Each reads only its own `callers.<key>` block and the `runtime` budget, and
writes `<outputs.root>/callers/<label>/`: the stages' outputs, `raw.vcf.gz`,
`normalized.vcf.gz`, a `run_manifest.json` with its fingerprint sidecar, and
runtime records. The labels are `freebayes`, `gatk_<joint calling>_<strategy>`
(e.g. `gatk_combinegvcfs_by_chrom`), `deepvariant_glnexus` and
`pop_var_caller`. Every caller stage is fingerprinted: a rerun reuses a
stage whose inputs and parameters are unchanged and reruns one whose are not;
`--force` reruns everything. What follows the caller stages is not reused the
same way: freebayes, GATK and DeepVariant + GLnexus concatenate the partitions
and normalize again on every run that is not a dry run, while pop_var_caller
reuses them when its last stage (the restriction) was reused. `--output-dir` overrides the run directory.

pop_var_caller's stages follow the caller's current command line (`pvc`,
[callers.md](callers.md#pop_var_caller)): `generate-psps` per sample, one
process each (the walk has no threads), in parallel over
`walk_parallelism.jobs`, each walking the run config's BED itself, which every
psp records as its ground. (A managed run walks whole contigs instead, so that
its psp and call do not depend on the BED and one psp serves later region sets;
a population run's alignments are cut to its regions, so walking whole contigs
gains nothing. Walking a fragmented BED was measured several times slower with
the retired pileup; that is unmeasured for pvc's walk.) Then, only with
`parameters: fit`, one `estimate-parameters` over every psp, which fits the
cohort's parameters, contamination included unless `fit_args` names
`--skip-contamination` (`pvc estimate-contamination`, a side tool, is not run),
with `RAYON_NUM_THREADS` and `--threads` set to `runtime.threads_per_job`
(unless `fit_args` sets `--threads` lower, once; never above it, never 0), its log
in `intermediate/pvc_call_parameters.log`.
Then one `call-from-psps` over every psp, with pvc's compiled-in defaults
(`parameters: defaults`, the default: a fit of one whole-genome sample takes
about 40-60 h, and defaults assume no base-quality calibration, no
contamination and no inbreeding -- not the same claim as a fit), the fit, or a
parameters file (`parameters: <path>`), and `runtime.threads_per_job` threads,
into `intermediate/call.vcf.gz`, its log (which records the parameters it
scored with) in `intermediate/pvc_calls.log`. It calls over the psps' recorded
ground: it takes no BED. Last, `restrict-to-regions` keeps the records whose POS lies
inside the BED (`bcftools view -T <BED intervals> --targets-overlap pos`), as
a managed run's VCF is restricted, into `raw.vcf.gz`. The run manifest records
`parameters` as configured and `caller_parameters`, the source the call scored
with (`defaults`, `fit` or `file`, a file by its sha256), and lists pvc's logs
among its `outputs`: `walk_logs` (each psp's `<SM>.psp.log`), `fit_log` (null
when nothing is fitted) and `call_log`.

`walk_args`, `fit_args` and `call_args` pass arguments to each stage; none may
restate what the runner hands the stage itself -- the reference, catalog,
alignments, BED, psps, output paths, parameters, the call's threads, the fit's
and the call's `--log`, the call's `--force`, or its `--tmp-dir` (its scratch
stays beside its VCF, where a killed call's is found and removed)
(`IBS_POP_VAR_CALLER_ARG_RESERVED`). What counts as a repeat (`--min-copies`,
`--min-period`, `--max-period`, `--max-str-len`, `--max-str-bundle-len`,
`--min-purity`) and which ground the SNP/indel model calls
(`--call-satellites`, `--generic-path-only`) are `walk_args` alone: every psp
records them and the fit and the call follow the psps (as of pop_var_caller
04077a95), so one in `fit_args` or `call_args` is refused
(`IBS_POP_VAR_CALLER_WALK_OPTION_IN_FIT_ARGS`,
`IBS_POP_VAR_CALLER_WALK_OPTION_IN_CALL_ARGS`), as is a value given to either
flag (`--generic-path-only=false`: `IBS_POP_VAR_CALLER_WALK_FLAG_WITH_VALUE`)
and an option of an earlier pvc command line, naming its replacement
(`IBS_POP_VAR_CALLER_STAGE_OPTION_RETIRED`; the table is in
[callers.md](callers.md#pop_var_caller)), all before anything is walked.
Before anything is walked, too, each stage's `--help` must document every
option the stage would be handed, the runner's and the configured ones
(`POP_VAR_CALLER_STAGE_OPTION_UNKNOWN`): a build with the current subcommands
but not their options is refused there. Every
stage names the repeat catalog, `reference.repeat_catalog` in the run config
(else `<fasta>.repeats.parquet`), which must be built -- unless `walk_args`
names `--generic-path-only`: then no stage reads or is handed a catalog, none
need be built, and the run manifest records `repeat_catalog: null`; with it,
`--call-satellites` or a setting of what counts as a repeat is refused, as pvc
refuses them (`IBS_POP_VAR_CALLER_GENERIC_PATH_ONLY_CONFLICT`). A walk is
reused while its alignment, the reference, the catalog, the BED, its arguments
and the pvc binary (by its sha256) are unchanged: adding a sample walks that
sample alone and runs the fit (if any), the call and the restriction again;
changing the call's arguments or a parameters file runs the call and the
restriction again; a psp rewritten runs again what reads it, not its walk.
Before a walk the runner removes what a killed walk of that sample left,
`<SM>.psp.<pid>.partial` (exact names only, 10-14 GB each on a whole genome),
and before the call `call.vcf.gz.tmp`, an earlier call's `pvc_calls.log`
(which pvc would refuse to write over) and the `pvc_tmp_*` scratch directories
a killed call leaves beside its VCF. `callers.pop_var_caller.binary_sha256` optionally pins
the binary. The earlier command line's `pileup_args`, `contamination_args`,
`var_calling_args`, `estimate_contamination` and `pileup_parallelism` are
refused, naming what replaced each.

`--dry-run` plans without calling: it writes a placeholder for every output
and a run manifest that says `dry_run`, which the dashboard skips. It takes
only a run directory that is absent, empty or holds an earlier dry run, and
refuses one that holds a real run; still, run it against a scratch study or an
`--output-dir` of its own, never over results you keep.

## Reference callset and comparisons

From the study root, after the callers:

```bash
CFG=config/<population>.yaml
ROOT=<outputs.root>
TK=../snp_caller_benchmark/scripts
podman exec snp-pipeline-dev uv run python $TK/build_pop_reference_callset.py --config $CFG
podman exec snp-pipeline-dev uv run python $TK/build_pop_reference_tables.py --config $CFG
for caller in freebayes gatk_combinegvcfs_by_chrom deepvariant_glnexus pop_var_caller; do
  podman exec snp-pipeline-dev uv run python $TK/build_pop_caller_comparison.py --config $CFG \
    --caller "$caller" \
    --caller-vcf "$ROOT/callers/$caller/normalized.vcf.gz"
done
podman exec snp-pipeline-dev uv run python $TK/build_pop_comparison_summary.py --config $CFG \
  --comparison-dir $ROOT/comparisons/freebayes \
  --comparison-dir $ROOT/comparisons/gatk_combinegvcfs_by_chrom \
  --comparison-dir $ROOT/comparisons/deepvariant_glnexus \
  --comparison-dir $ROOT/comparisons/pop_var_caller
podman exec snp-pipeline-dev uv run python $TK/build_population_structure.py --config $CFG \
  --allele-universe union
podman exec snp-pipeline-dev uv run python $TK/build_population_structure.py --config $CFG \
  --allele-universe reference
podman exec snp-pipeline-dev uv run python $TK/build_population_bundle.py --config $CFG
```

| Stage | Writes under `outputs.root` |
| --- | --- |
| `build_pop_reference_callset.py` | `truth/`: the cohort's reference callset from the sample table's `truth_vcf`s, normalized as the callers are (`truth_reference_cohort.normalized.vcf.gz`) |
| `build_pop_reference_tables.py` | `truth/tables/`: `truth_reference_alleles.tsv`, `truth_reference_genotypes.tsv` |
| `build_pop_caller_comparison.py` | `comparisons/<caller>/`: the caller's alleles and genotypes, allele and genotype concordance, allele frequency, `ploidy_quarantine.tsv`, `comparison_manifest.json` |
| `build_pop_comparison_summary.py` | `tables/`: compact summaries for the dashboard (all of `comparisons/*` without `--comparison-dir`) |
| `build_population_structure.py` | `population_structure/<universe>/`: distance metrics and matrix correlations, over the union of alleles or the reference's |
| `build_population_bundle.py` | `run_manifest.json`, `config/effective_config.yaml`, `tables/runtime.tsv` and `inputs/`; the manifest records the global tables (`tables/sample_accuracy.tsv`, `allele_concordance.tsv`, ...) and Parquet datasets the other stages wrote, with their sizes and fingerprints, but does not write them |

The reference, comparison, summary and structure stages take `--output-dir`
to write elsewhere, `--force` to rebuild and `--dry-run`; the reference
callset, reference tables and caller comparison also take `--bcftools`. The
bundle takes only `--config`, `--output-root` and `--created-at`, and its
`--output-root` is also where it reads `callers/` from.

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
for caller in freebayes gatk_combinegvcfs_by_chrom deepvariant_glnexus pop_var_caller; do
  podman exec snp-pipeline-dev uv run python \
    ../snp_caller_benchmark/scripts/renormalize_pop_caller_run.py \
    --config config/<population>.yaml \
    --caller "$caller"
done
```

For each caller it holds the whole caller budget
([callers.md](callers.md#caller-slots)), so no managed caller run overlaps it. It refuses a run with no `run_manifest.json`, a dry run's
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
reference callset, reference tables, every caller comparison, the comparison
summary, both population-structure universes, the bundle. The reference
callset is normalized again by the first command on its own, because its
fingerprint names the normalization. The block-decomposition audit, if it is
kept, reads the comparisons' `ploidy_quarantine.tsv` and is rebuilt after
them. The CNV context depends only on the CNV callset, the reference index and
the regions, so a caller run does not make it stale.
