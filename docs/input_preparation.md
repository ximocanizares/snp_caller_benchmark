# Preparing inputs

Region files, coverage subsamples, regional CRAMs and VCFs: the inputs the
benchmarks read, built from the downloads ([downloads.md](downloads.md)).
Every tool here takes explicit paths, and the locations that matter --
inputs, outputs -- have no default; the few defaults there are are named
below. Commands are shown in container form, which is where samtools and
bcftools are; the pure-Python ones also run on the host with `uv run`.

## Region files and their pins

A region file (BED) is data: it lives outside git, under the study's `source/`
or `data/`, and the machine configuration names it under `intervals.<name>`
(and as a dataset sample's `confident_bed` where a workflow reads it that way).
What git records is its identity, in the study's
`config/intervals.manifest.yaml`:

```yaml
intervals:
  <name>:
    sha256: <sha256sum of the file>
    intervals: <number of interval lines>
    contigs: <number of distinct contigs>
    bases: <sum of end - start>
```

Header, blank, `track` and `browser` lines are not intervals. For a BED with
no such lines:

```bash
sha256sum <regions.bed>
wc -l < <regions.bed>
cut -f1 <regions.bed> | sort -u | wc -l
awk '{ s += $3 - $2 } END { print s }' <regions.bed>
```

`uv run python -m snp_pipeline.project_config --check` compares every pinned
name that the machine configuration also declares under `intervals`, with an
existing file, against that file, and refuses a changed checksum
(`INTERVAL_CHECKSUM_MISMATCH`) or extent (`INTERVAL_EXTENT_MISMATCH`). A
pinned name the machine does not declare, or whose file is absent, is not
checked. Among the runners, the coverage benchmark
(`run_coverage_benchmarks.py`) checks the BEDs it reads the same way, before
any hap.py work, and prints a `NOTE` for a BED no interval names; the coverage
robustness callers (`run_coverage_robustness_callers.py`) check the interval a
run config's `calling_regions` names, before anything is written. The
repeatability runner and the HipSTR loci build do not (the loci build records
each BED's sha256), so run `--check` before them. A region file whose checksum
changes is a different experiment: bump its entry in the same commit as
whatever regenerated it.

### A calling BED of whole contigs

A study that calls whole chromosomes rather than each sample's confident
regions writes them as a region file like any other, from the reference's
`.fai`: one line `<contig> 0 <length>` per selected contig, in the `.fai`'s
order. Select the contigs with exactly one of `--contigs <name> [<name> ...]`
or `--contig-regex <regex>`, which must match a whole contig name (so
`chr([1-9]|1[0-9]|2[0-2])` takes `chr1` to `chr22` and leaves
`chr2_KI270715v1_random`, `chrX` and `chrM`):

```bash
uv run python ../snp_caller_benchmark/scripts/build_contig_bed.py \
  --fai <reference.fa.fai> \
  --contig-regex 'chr([1-9]|1[0-9]|2[0-2])' \
  --output data/intervals/<name>.bed
```

It prints the file's `config/intervals.manifest.yaml` entry -- its sha256 and
extent, as `--check` computes them -- to paste under `intervals:`, keyed by the
output's name without `.bed` unless `--interval-name` says otherwise; then
declare the file under `intervals.<name>` in the machine configuration. A
contig the `.fai` lacks (`CONTIG_BED_CONTIG_UNKNOWN`), a selection that
matches nothing (`CONTIG_BED_SELECTION_EMPTY`), a regex that does not compile
(`CONTIG_BED_REGEX_INVALID`), a missing or unreadable `.fai` or a malformed
line in it (`CONTIG_BED_FAI_INVALID`, naming the line) and an existing output
without `--force` (`CONTIG_BED_OUTPUT_EXISTS`) are refused before anything is
written; an output that cannot be written, such as a directory, is refused
too (`CONTIG_BED_OUTPUT_UNWRITABLE`). The
same module runs as `python -m snp_pipeline.contig_bed`. A coverage benchmark
run config calls over it with `calling_regions: <name>`
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#inputs)).

## GIAB regions

### Stratified evaluable BEDs

Intersect a sample's confident BED with each GIAB stratification listed in a
stratification config (the toolkit's
[`config/stratifications.example.yaml`](../config/stratifications.example.yaml):
one `id` and `bed` per stratum):

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_stratification_beds.py \
  --confident-bed source/giab/<sample>_confident.bed \
  --config config/stratifications.local.yaml \
  --output-dir source/stratifications/<sample>
```

It writes `<stratum id>.bed` per stratum and `stratifications.json`.

### The trio's common evaluable BED

Mendelian analysis needs regions every trio member is evaluable in:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/build_trio_common_bed.py \
  --child-bed source/giab/HG002_confident.bed \
  --father-bed source/giab/HG003_confident.bed \
  --mother-bed source/giab/HG004_confident.bed \
  --output-bed source/giab/trio_common_evaluable.bed
```

It writes the BED and, beside it, `trio_common_evaluable.metadata.json`
(`--metadata-json` to put it elsewhere): the inputs, interval counts and
evaluable bases before and after merging, and the common evaluable bases.
`--child-sample-id`, `--father-sample-id` and `--mother-sample-id` default to
HG002, HG003 and HG004.

## Coverage subsamples

### Deterministic target coverages

`snp_pipeline.coverage` downsamples one alignment to each target mean
coverage, measured over the BED it is given, with each seed. Every output
records its source, target, achieved coverage, sampling fraction, seed and
commands.

```bash
podman exec snp-pipeline-dev uv run python -m snp_pipeline.coverage \
  --input-cram source/giab/<sample>_reads.cram \
  --reference-fasta source/genomes/<reference>.fa \
  --regions-bed source/giab/<sample>_confident.bed \
  --output-dir source/coverage/<sample> \
  --sample-id <sample> \
  --target-coverage 5 --target-coverage 10 --target-coverage 20 --target-coverage 30 \
  --seed 42 --seed 43 --seed 44 \
  --output-format bam
```

Outputs are `<output-dir>/<sample>.<label>.seed<seed>.<bam|cram>` with their
index and a coverage record, `<sample>.<label>.seed<seed>.coverage.json` for a
CRAM and `<sample>.<label>.seed<seed>.bam.coverage.json` for a BAM; labels
look like `5x` or `2p5x`. The whole alignment is downsampled; the BED is only
where coverage is measured. Without `--target-coverage` the
targets are 5, 10, 20 and 30; without `--seed`, 42. One seed is enough for a
pilot; several give the final uncertainty bands. The coverage and
repeatability runners read these through the machine configuration's
`datasets.<dataset>.templates.coverage_alignment`, e.g.
`${source}/coverage/{sample}/{sample}.{label}.seed{seed}.bam`, so write them
where that template points, in the format it names.

`scripts/build_coverage_crams.sh` runs the same module from where it is
called, with the same options: from the study root, relative paths resolve
against the study.

### Regional alignments

`scripts/prepare_giab_regional_coverage_crams.sh` is a different thing: it
keeps only the reads inside each sample's regions BED (`samtools view -L`),
downsampled to a target mean coverage measured over that BED, and writes
`<output-dir>/<sample>/<sample>.<label>.seed<seed>.regions.cram` with its
index and a `.regions.coverage.json` record (`coverage-regional-cram-v1`).
Every input comes from the machine configuration's dataset: the reference,
each sample's `source_alignment`, and the BED its `--regions-field` names
(default `confident_bed`). It needs samtools, so run it in the container,
from the study root:

```bash
podman exec snp-pipeline-dev bash -lc 'cd /workspace && \
  ../snp_caller_benchmark/scripts/prepare_giab_regional_coverage_crams.sh \
    --dataset <dataset> --output-dir data/coverage_regions \
    --coverage 30 --seed 42 --seed 43 --seed 44'
```

`--dataset`, `--output-dir`, and at least one `--coverage` and `--seed` are
required; `--sample-id` (repeatable) narrows the dataset's samples;
`--config`, `--threads`, `--force` and `--check-only` (validate the inputs and
print the plan) are the rest. The log and a lock go in the output directory
(the log under `GIAB_COVERAGE_LOG_DIR` when that is set). Nothing else
calls it: the coverage robustness runner builds a missing alignment with
`snp_pipeline.coverage`, as above.

### A random coverage per alignment

One random integer coverage between 5x and 20x for every BAM or CRAM in a
directory; outputs are sorted, indexed, and listed in
`<output-dir>/random_coverage_manifest.tsv`:

```bash
podman exec snp-pipeline-dev ../snp_caller_benchmark/scripts/build_random_coverage_alignments.sh \
  --input-dir source/input_alignments \
  --output-dir data/random_coverage \
  --reference-fasta source/genomes/<reference>.fa
```

`--output-format bam` writes BAM. `--min-coverage`, `--max-coverage`,
`--random-seed` (default 42), `--threads` and `--force` are the other options.

### A fixed number of reads

```bash
podman exec snp-pipeline-dev ../snp_caller_benchmark/scripts/build_subsample_cram.sh \
  <input.cram> <reference.fa> <target reads> <output.cram>
```

It samples with seed 42, drops repeated tags from the `@RG` header lines,
indexes the output and writes `<output without .cram>.count.txt` and
`<output without .cram>.stats` beside it.

### Contamination

Mix each sample's reads with reads of other samples (1-2% by default):

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/sample_contamination_simulator.py \
  --input-dir data/random_coverage \
  --output-dir data/contaminated \
  --reference-fasta source/genomes/<reference>.fa
```

It reads the coverages from `<input-dir>/random_coverage_manifest.tsv` when
present (`--coverage-manifest` otherwise) and writes
`<output-dir>/contamination_manifest.tsv`. `--max-donors`,
`--min-contamination-percent`, `--max-contamination-percent` and `--seed` set
the mixture.

## Regional extracts

### Reads overlapping a BED, from a directory of CRAMs

Smaller, coordinate-sorted, indexed CRAMs from every `*.cram` in a
directory, with only mapped reads overlapping the BED and each original header
kept. Every CRAM must have its `.crai`: one without aborts the run
(`CRAM_INPUT_INDEX_MISSING`). Inputs are never modified; existing outputs are
refused unless `--force`:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/extract_cram_regions.py \
  --input-dir <CRAM directory> \
  --output-dir <output directory> \
  --regions-bed <regions.bed> \
  --reference-fasta source/genomes/<reference>.fa \
  --threads 8
```

The reference is optional when samtools can resolve it from the CRAM header or
its reference cache. `--suffix x` names outputs `<name>_x.cram`.

### VCF records inside a BED, from chromosome-split VCFs

The extractor picks each chromosome's VCF from the chromosome token in its file
name and streams the records, so it does not trust tabix indexes that list
chromosomes a split file does not hold:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/extract_vcf_positions_in_bed.py \
  --regions-bed <regions.bed> \
  --vcf-dir source/vcfs_by_chromosome \
  --vcf-glob "*.vcf.gz" \
  --output results/vcf_positions_in_regions.tsv
```

When file names are ambiguous, map chromosomes explicitly (repeatable), or
give a pattern:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/extract_vcf_positions_in_bed.py \
  --regions-bed <regions.bed> \
  --vcf-map chr1=source/vcfs/sample.chr1.vcf.gz \
  --vcf-map chr2=source/vcfs/sample.chr2.vcf.gz \
  --output positions.tsv
```

(`--vcf-pattern 'source/vcfs/sample.{chrom}.vcf.gz'` does the same by
pattern.) A record is kept when its 1-based `POS` lies in the 0-based,
half-open BED interval; `--overlap-mode ref-span` also keeps indels whose REF
span overlaps an interval. `--allow-missing-chromosomes` tolerates BED
chromosomes with no VCF.

## 1000 Genomes cohort inputs

### Random samples: regional BAMs and matching VCFs

Select random samples and write, per sample, one sorted, indexed regional BAM
and the matching single-sample VCF:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/select_1000_genomes_regions.py \
  --sample-count 20 \
  --regions-bed <regions.bed> \
  --alignment-dir <CRAM directory> \
  --vcf-dir <per-chromosome VCF directory> \
  --reference-fasta source/genomes/<reference>.fa \
  --output-dir data/<cohort name> \
  --seed 42 \
  --threads 8
```

It writes `bams/`, `vcfs/` and `metadata/` under `--output-dir`;
`metadata/selected_samples.txt` records the selection. `--sample` (repeatable)
restricts the eligible samples before the draw. `--vcf-glob` defaults to
`*.recalibrated_variants.vcf.gz` (the 1000 Genomes per-chromosome callsets),
and `--reference-fasta` to
`source/1000_genomes/genome/GRCh38_full_analysis_set_plus_decoy_hla.fa`, one
study's layout: pass it. Inside the container, every
directory a `source/` symlink points into has to be mounted
(`container.data_mounts`).

### The population's variable SV/CNV calls

`build_1000g_ibs_variable_vcf.sh` subsets the 1000 Genomes SV/CNV callset to
one population's samples and keeps the sites still polymorphic among them --
the input of the population CNV context ([population.md](population.md)).
The callset, the population table and the population are required; the
outputs default to the workspace's (`SNP_PIPELINE_WORKSPACE_ROOT`, else the
working directory) `data/1000_genomes_snv`:

```bash
../snp_caller_benchmark/scripts/build_1000g_ibs_variable_vcf.sh \
  --source-vcf <ALL.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.vcf.gz> \
  --population-table <20130606_g1k_3202_samples_ped_population.txt> \
  --population <population> \
  --out-dir data/1000_genomes_snv --threads 4
```

It needs bcftools (run it in the container, or on a host that has it) and
writes `<population>.<callset name without ALL. and .vcf.gz>.variable.vcf.gz`
(for the callset above,
`<population>.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.variable.vcf.gz`)
with its index, the sample lists (`<population>.samples.txt`, those missing
from the VCF) and a `README.md` describing the build. `--output-vcf` names
the VCF's path. `SOURCE_VCF`, `POPULATION_TABLE`, `POPULATION`, `OUT_DIR`,
`OUTPUT_VCF` and `THREADS` stand in for an option not given; none has a
default but the output directory and the threads (4).

### SSR loci CRAMs

Extract the reads over an SSR locus BED from each `*.final.cram` of a directory,
sorted and indexed, one CRAM per sample; sequential and resumable (a sample
whose output is valid is skipped):

```bash
podman exec snp-pipeline-dev ../snp_caller_benchmark/scripts/extract_ibs_ssr_crams.sh \
  --input-dir <CRAM directory> \
  --output-dir <output directory> \
  --reference <reference.fa> \
  --bed <SSR loci BED> \
  --expected-regions <number of loci> \
  --output-label <label> \
  --threads 4 --dry-run
```

`--input-dir`, `--output-dir`, `--reference`, `--bed` and
`--expected-regions` are required: the BED must hold exactly that many
regions, so another BED is not extracted by mistake. Each sample's output is
`<output-dir>/<sample>.<label>.sorted.cram`; `--output-label` defaults to the
BED's file name without `.bed`. `--expected-samples` (or
`IBS_EXPECTED_SAMPLES`) is the sample count expected, if any; another count is
reported, not refused. `--dry-run` checks every input and lists each sample's
input and output without writing anything; drop it to extract.

### One BED from several CRAM collections

`prepare_pop_selected_bed_crams.py` extracts one pinned BED from each
collection of whole-genome CRAMs a run config lists (for example a
random-coverage and a contaminated collection), checking the BED's checksum,
interval count and selected bases before it starts:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/prepare_pop_selected_bed_crams.py \
  --config config/<selected BED CRAMs>.yaml preflight
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/prepare_pop_selected_bed_crams.py \
  --config config/<selected BED CRAMs>.yaml run
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/prepare_pop_selected_bed_crams.py \
  --config config/<selected BED CRAMs>.yaml verify
```

`preflight` reports the plan, `run` extracts (`--jobs`,
`--threads-per-job`, `--force`), `verify` audits the outputs. `--config` is
required. The run config (`schema_version: ibs-selected-bed-crams-config-v1`;
[`config/selected_bed_crams.example.yaml`](../config/selected_bed_crams.example.yaml)
documents every key) says:

- `reference_fasta`, and `regions_bed` with `expected_regions_sha256`,
  `expected_interval_count` and `expected_selected_bases`; the BED must be
  sorted in reference order and non-overlapping. Optionally
  `expected_contigs`, the contigs it must cover exactly;
- `collections`: one or more, by any name, built in the order given, each an
  `input_dir`, an `output_dir` that must be `<input_dir>/selected_bed` (no two
  the same), and a `filename_glob` ending in `.cram`; each collection must hold
  exactly `expected_sample_count` CRAMs, each with its `.crai`, and every
  collection the same samples;
- `sample_id_pattern` (optional): the regular expression, with one group, that
  reads a sample id from a CRAM's file name; by default everything before the
  first dot (`HG01500.final.cram` is `HG01500`);
- `runtime` (`jobs`, `samtools_threads_per_job`, `max_total_threads`) and
  `tools`.
