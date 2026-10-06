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
  for caller in freebayes gatk deepvariant join_per_sample truth; do
    tail -n +2 "$T/mendelian_parts/$caller.tsv"
  done
} > "$T/mendelian.tsv"
```
