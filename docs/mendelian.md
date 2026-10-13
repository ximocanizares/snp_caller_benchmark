# Mendelian consistency

A genotype-based Mendelian summary of a trio called over the regions all three
members are evaluable in, with the tables the Mendelian dashboard reads.

## Order of the steps

1. The trio's common evaluable BED
   ([input_preparation.md](input_preparation.md#the-trios-common-evaluable-bed)),
   and the truth VCFs subset to it.
2. Call child, father and mother over that one BED with each caller
   ([callers.md](callers.md)); all three runs of a caller share its run id.
3. One `build_mendelian_table.py` run per caller, and one more over the truth
   trio.
4. Concatenate the per-caller summaries into `mendelian.tsv`.
5. The trio summary tables ([trio_summary.md](trio_summary.md)) and the
   Mendelian dashboard ([dashboards.md](dashboards.md)).

## What is testable

A site is testable when all three samples have a diploid, non-missing `GT`
under the standard reading of a VCF: the trio is merged with
`bcftools merge -0`, so a sample with no record at a position is `0/0`, not
`./.`. (Figures produced before the pipeline applied that reading -- when a
dashboard built its own trio sites and read a missing record as `./.` -- are
not comparable with these: the old reading shrank the denominator, and a
caller could show zero violations because of it.)

## One caller

Every table carries exactly one caller, so each caller gets its own run and
its own files under `<tables>/mendelian_parts/`, where `<tables>` is the
directory the dashboards read, `<results>/trio_benchmark/tables`. Run it once
per caller, in the container, from the study root:

```bash
T=results/trio_benchmark/tables/mendelian_parts
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_mendelian_table.py \
  --child-vcf results/<run_id>/<caller>/HG002/normalized.vcf.gz \
  --father-vcf results/<run_id>/<caller>/HG003/normalized.vcf.gz \
  --mother-vcf results/<run_id>/<caller>/HG004/normalized.vcf.gz \
  --regions-bed <trio common BED> \
  --caller <caller> \
  --run-id <run_id> \
  --coverage <coverage> \
  --region-stratum <region stratum> \
  --output $T/<caller>.tsv \
  --violations-output $T/<caller>.violations.tsv \
  --gq-output $T/<caller>.gq.tsv \
  --genotype-patterns-output $T/<caller>.genotype_patterns.tsv \
  --qual-sweep-output $T/<caller>.qual_sweep.tsv \
  --gq-qual-sweep-output $T/<caller>.gq_qual_sweep.tsv \
  --genotype-pattern-qual-sweep-output $T/<caller>.genotype_pattern_qual_sweep.tsv \
  --testability-qual-sweep-output $T/<caller>.testability_qual_sweep.tsv \
  --denovo-review-output $T/<caller>.denovo_review.tsv \
  --variant-quality-output $T/<caller>.variant_quality.parquet \
  --truth-child-vcf <truth HG002, subset to the BED> \
  --truth-father-vcf <truth HG003, subset to the BED> \
  --truth-mother-vcf <truth HG004, subset to the BED>
```

- The trio is the GIAB Ashkenazi one (HG002, son of HG003 and HG004) unless
  `--child-sample-id`, `--father-sample-id` and `--mother-sample-id` name
  another, such as the Han Chinese trio (HG005, HG006, HG007). They label the
  per-variant records of `--variant-quality-output`, from which the dashboard
  takes the samples it draws; the three VCFs are read by position, child,
  father and mother, whatever their sample columns are called. Any caller
  name is accepted; tables put the callers the toolkit knows first, any other
  after them by name, and the truth last.
- `--run-id` is the run's id, the one its hap.py accuracy rows carry when
  that run is benchmarked with `full_coverage.run_id: directory`
  ([giab_coverage_benchmark.md](giab_coverage_benchmark.md#a-run-that-is-not-a-coverage-sweep)).
- `--region-stratum` must be the label the hap.py accuracy over the same BED
  carries (its run config's `region_stratum`): the trio summary's Pareto pairs
  a point only with Mendelian rows of its own stratum.
- Everything from `--qual-sweep-output` down is what the Mendelian dashboard
  reads per caller; it takes the callers and the truth row from
  `mendelian.tsv` (below) and shows no panels without it. The dashboard opens
  no VCF: when a table is absent it says which file
  is missing and which command writes it, and shows no panel for that caller.
- `--testability-qual-sweep-output` and `--denovo-review-output` compare the
  caller with the truth trio's exact alleles, so they need all three
  `--truth-*-vcf`; the CLI refuses them without the truth, and refuses the
  truth when no output uses it.
- `--filter-mode` (`ALL`, `PASS`; both by default), `--gq-threshold`
  (0 to 60 by tens by default) and `--replicate` are the other dimensions.

Each swept output writes a `.metadata.json` beside its table carrying the QUAL
threshold grid per filter mode and a fingerprint of it. The grid is drawn from
the callset, at ranks of its variants, so it differs between filter modes and
between runs with a different `--qual-sweep-points` (default 200); the
fingerprint is what stops two such runs being joined unnoticed. The dashboard
refuses to join a caller's tables whose sidecars disagree, and its QUAL control
offers the grid's own points: a value between two of them is not a threshold
anything was summarized at. `--denovo-review-output` has one row per candidate
with the highest QUAL threshold at which it still stands, so a reader selects
a threshold from the grid rather than recomputing.
`--genotype-pattern-qual-sweep-output` is by far the largest table and the
only one whose cost grows with the grid; a smaller `--qual-sweep-points`
helps when it is the table wanted.

## How it reads, and what it holds

The builder holds one contig of the trio at a time (plan P3.2); its outputs
are byte for byte those of the builder that held the whole callset
(`tests/test_mendelian_golden.py`, golden files written by that builder).
`scripts/build_mendelian_table.py` runs `snp_pipeline.benchmark.mendelian_build`.

- **Inputs.** The VCFs must be bgzipped, each with a `.tbi` or `.csi` beside
  it. One without an index is indexed first, as before, with `bcftools index
  -t`, which writes `<vcf>.tbi` beside the VCF: its directory must be
  writable. `--regions-bed` may be plain or bgzipped (gzip is told by the
  file's first bytes). A BED with `track` or `browser` lines is refused by
  `bcftools merge -R` itself (`MENDELIAN_COMMAND_FAILED`), as it always was.
- **Arguments first.** Every argument is checked before any input is read:
  the truth VCFs an output needs or no output uses
  (`MENDELIAN_TRUTH_VCFS_MISSING`, `MENDELIAN_TRUTH_VCFS_UNUSED`), the grid
  size (`MENDELIAN_QUAL_SWEEP_POINTS_UNUSED`, `..._INVALID` below two
  points), negative `--gq-threshold` (`MENDELIAN_GQ_THRESHOLD_INVALID`), the
  run's labels (`MENDELIAN_ARGUMENT_INVALID`: a blank caller, a coverage not
  finite and positive, a replicate below one), and two outputs, or an output
  and a sidecar, on one path (`MENDELIAN_OUTPUT_PATHS_COLLIDE`).
- **Sites.** Each trio -- the caller's and, when an output compares with it,
  the truth's -- is merged once, `bcftools merge -R <BED> -m none -0`, into a
  BCF in the scratch directory, whatever the filter modes. `bcftools query`
  of it is read a contig at a time, in the order the BED first names its
  contigs (the order `bcftools merge -R` writes them in); a merged trio whose
  contigs come out of that order is refused
  (`MENDELIAN_MERGE_ORDER_UNEXPECTED`) rather than misjoined. The PASS view is
  the merged sites `bcftools view -f PASS,.` keeps: a FILTER of `.`, or one
  listing PASS (`bcftools merge` writes a member's `q10;PASS` as `q10`). The
  truth trio is merged by every build that compares with it: about a minute
  of a whole-genome build, not worth a cache shared by the runs.
- **Records.** The outputs built on QUAL -- the grid, the four sweeps, the de
  novo review -- read each sample's records of a contig through `tabix` (the
  file's own lines), restricted to the BED as before (REF span overlap).
  `--variant-quality-output` reads them once more, a (sample, contig) at a
  time, in its own order. One tabix call reads up to 1,000 contigs (and at
  most 60,000 characters of their names), so a human genome is one call per
  sample and pass, and an assembly of 10^5 scaffolds about a hundred, not one
  per scaffold. Of an allele a sample's VCF writes more than once on a
  contig the BED names, the first record is read and the others dropped --
  the toolkit's rule for caller VCFs
  ([giab_coverage_benchmark.md](giab_coverage_benchmark.md#alleles-written-more-than-once)),
  which used to be a refusal (`Duplicate normalized allele`). The merged
  trio's later rows of such an allele -- `bcftools merge` writes a member's
  later records of it in rows of their own, the other members absent -- are
  dropped too, which is merging the VCFs with their repeats removed. Each
  VCF that dropped records, and the merged trio, gets a `WARNING
  [DUPLICATE_ALLELES_DROPPED]` line on stderr, and the tables' sidecars a
  `duplicate_alleles_dropped` record: each member VCF that dropped records,
  with its sample, and the merged trio's rows (`merged_site_rows_dropped`);
  none when nothing was dropped.
  A derived caller's VCF ([giab_coverage_benchmark.md](giab_coverage_benchmark.md#derived-callers))
  is a member VCF like any other, at its run's path.
- **Held.** One contig's sites, records and truth sites, the summary, GQ and
  genotype-pattern counts, and 8 bytes per member QUAL, from which the grid
  is drawn once every contig is read. The swept families then read the sites
  again from a gzip spool the first read writes; the de novo candidates wait
  on disk a contig at a time; the violations are written as they come, the
  per-variant Parquet one row group of 200,000 records at a time. Peak
  memory is the largest contig's plus the QUAL arrays.
- **Scratch.** The merged BCFs, the spool and the de novo blocks go to a
  directory of the build's own, `.<output>.scratch-<random>` beside
  `--output`, or one under `--scratch-dir`; never `TMPDIR`, whose filesystem
  is often the root's and small. Before the merge the build refuses to start
  (`MENDELIAN_SCRATCH_SPACE`) when the scratch and the staged outputs would
  not fit, estimated from the inputs' sizes: each merged trio 0.75 of its
  three VCFs, the spool 1.0 of the caller's VCFs (and of the truth's for
  the testability sweep), the de novo blocks 0.5, and beside the outputs the
  Parquet 1.0, the de novo table 0.5 and the violations 0.3 of the caller's
  VCFs, plus 64 MB -- measured factors (0.48 and 0.41, 0.8, 0.33, 0.85, 0.2
  on a synthetic whole-genome trio) rounded up. The merged BCFs and the spool
  are removed once the counts are done, the de novo blocks once their table
  is written, before the Parquet pass; the directory when the build ends.
  On a synthetic whole-genome trio (177 MB of caller VCFs, 63 MB of truth
  VCFs) the peak beside the outputs was 347 MB, the staged outputs included (the merged BCFs alone were 110 MB); nothing was written under `TMPDIR`.
- **Published together.** Every output and sidecar is written beside its
  target (`.<target>.<random>`) and renamed over it only once the whole build
  has succeeded, each with the mode a plain write gives it: a build that
  fails -- a refusal, a tool failing, a full disk -- leaves every previous
  output as it was and no staged file. A crash between two renames can leave
  a mix; `--skip-fresh` (below) says when.
- **One build of an output set at a time.** A lock beside `--output`
  (`.<output>.lock`) refuses a second build of the same outputs
  (`MENDELIAN_OUTPUT_BUSY`); under it, what a killed build left beside the
  outputs is removed -- its staged files and scratch directory, found by
  their exact names (`.<target>.<random>`, never a sibling `<target>.gz`'s),
  and its directory under `--scratch-dir`, named after the output set.
- **Fresh outputs skipped.** With `--skip-fresh` the build does nothing when
  its dependency manifest, `<output>.metadata.json`, records the same inputs
  (each VCF and its index, and the BED, by path, size and modification time),
  the same command line, the same tool versions (bcftools; tabix and pyarrow
  when read or written) and the outputs as they are; otherwise it builds them
  and writes the manifest last, having removed it before replacing anything.
  It prints `FRESH <output>` when it skips. Without `--skip-fresh` no manifest
  is written and an existing one is removed. A launcher of many trios passes
  it so that a rerun redoes only the trios whose inputs changed.
- **Failures.** bcftools failing -- the merge, the query, an index --
  (`MENDELIAN_COMMAND_FAILED`, `MENDELIAN_COMMAND_UNAVAILABLE`) and tabix
  failing (`TABIX_FAILED`, `TABIX_UNAVAILABLE`) are refused with the end of
  the tool's standard error; a reader that stops early stops the tool and
  waits for it.
- **Measured** on a synthetic whole-genome-shaped trio (22 contigs with the
  lengths of a human autosome set, 4.4M records per sample, 5.9M merged
  sites, a 266k-interval BED, every output): 2,004 s (33 min) and 1.26 GB
  peak RSS, on a machine shared with the test suite; the first streaming
  delivery took 1,880 s and 1.24 GB, its 314 MB of scratch under `TMPDIR`;
  every output byte-identical. The builder that held the whole callset took
  34 min and 20.2 GB on a 4.9M-record trio. On one contig of chr20's size
  (110k records per sample): 48 s and 0.46 GB, against 47 s and 0.53 GB.
  The peak is the largest contig's (8.6 % of the genome there).

## The truth trio

The dashboard's truth row and its truth GQ panel come from one more run of the
same command, with the three truth VCFs as the trio, `--caller truth`, and no
sweep and no `--truth-*-vcf` (truth has no QUAL threshold of its own on that
page, only the per-variant records the GQ summary reads):

```bash
T=results/trio_benchmark/tables/mendelian_parts
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_mendelian_table.py \
  --child-vcf <truth HG002, subset to the BED> \
  --father-vcf <truth HG003, subset to the BED> \
  --mother-vcf <truth HG004, subset to the BED> \
  --regions-bed <trio common BED> \
  --caller truth \
  --run-id <run_id> \
  --coverage <coverage> \
  --region-stratum <region stratum> \
  --output $T/truth.tsv \
  --violations-output $T/truth.violations.tsv \
  --gq-output $T/truth.gq.tsv \
  --genotype-patterns-output $T/truth.genotype_patterns.tsv \
  --variant-quality-output $T/truth.variant_quality.parquet
```

## mendelian.tsv

`<tables>/mendelian.tsv`, which the Mendelian dashboard and the trio summary
read, is the per-caller
summaries -- truth included -- under one header:

```bash
T=results/trio_benchmark/tables
{ head -n 1 "$T/mendelian_parts/truth.tsv"
  for caller in freebayes gatk deepvariant pop_var_caller truth; do
    tail -n +2 "$T/mendelian_parts/$caller.tsv"
  done
} > "$T/mendelian.tsv"
```
