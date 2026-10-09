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

## Stratification sets

hap.py reports accuracy inside any number of strata -- homopolymers,
segmental duplications, low mappability, a sample's own difficult regions --
when it is given `--stratification`, a TSV of `<id><TAB><BED>` lines. A study
says which strata its runs get with a stratification set, and the toolkit
checks them by checksum before any run uses them. Three files are involved;
the coverage benchmark runner is what uses them
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#per-stratum-accuracy)).

1. **The source**, declared in the machine configuration: a release of
   stratification BEDs with an index in hap.py's own format, one line per
   stratum, `<id><TAB><path>`, each path relative to the index's directory.
   `reference`, optional, names the `references` entry the strata are
   coordinates of: a run against another reference then refuses the source.

   ```yaml
   stratification_sources:
     <source name>:
       index: ${source}/<release>/<index>.tsv
       reference: <references name>   # optional
   ```

   `python -m snp_pipeline.project_config --check` reads every index and
   requires every file it lists and the reference it names. Refused: an index
   that cannot be read (`STRATIFICATION_INDEX_UNREADABLE`); a line with another
   number of columns, a column with surrounding whitespace, a path that is
   absolute or leaves the index's directory, or no stratum at all
   (`STRATIFICATION_INDEX_INVALID`); an id given twice
   (`STRATIFICATION_INDEX_DUPLICATE_ID`); a listed file this machine does not
   have (`STRATIFICATION_INDEX_FILE_MISSING`); and a `reference` no
   `references` entry has (`MACHINE_CONFIG_REFERENCE_UNKNOWN`). A misspelt key
   of a source is refused when the configuration loads
   (`MACHINE_CONFIG_INVALID`).

2. **The set**, a file the study tracks, made from the toolkit's
   [`config/stratification_set.example.yaml`](../config/stratification_set.example.yaml)
   (`stratification-set-v1`): its `name` (a directory name), the `source` it
   selects from, `common` selectors for every sample, under `samples` each
   sample's own selectors keyed by sample id, and the `pins` file beside it.
   A selector is a `directory` of the index's paths (every stratum under it,
   by whole path components), an exact `id`, an `id_glob` (`fnmatch`,
   case-sensitive), or a `directory` with an `id_glob`. A sample's strata are
   the common ones and its own, in the index's order; another sample's are
   never applied to it. Every sample a run uses the set for must be listed
   (an empty list for one with only the common strata).

   Refused when the set file is read: no such file
   (`STRATIFICATION_SET_MISSING`); a file that is not a mapping, a missing or
   unknown key, another `schema_version`, a `name` that is not a directory
   name, a sample id with whitespace or a comma, and a `pins` that is
   absolute or the set file itself (`STRATIFICATION_SET_INVALID`); and a
   selector of another shape (`STRATIFICATION_SELECTOR_INVALID`). Refused when
   it is resolved against the index: a source the machine does not declare
   (`MACHINE_CONFIG_STRATIFICATION_SOURCE_UNKNOWN`), a selector that selects
   nothing (`STRATIFICATION_SELECTOR_MATCHES_NOTHING`, naming it), a stratum
   selected twice for one sample (`STRATIFICATION_SELECTION_DUPLICATE`), a
   selected id hap.py uses itself (`*`, `CONF`, `TS_contained`,
   `TS_boundary`; `STRATIFICATION_ID_RESERVED`), and a selected id with
   whitespace or any of `, : ; = |`, which hap.py cannot carry intact
   (`STRATIFICATION_ID_INVALID`).

3. **The pins**, written from the study root, then committed:

   ```bash
   uv run python -m snp_pipeline.benchmark.stratification_set pin config/<set>.yaml
   ```

   The pins file (`stratification-pins-v1`) records the set's name, its
   source, the index's sha256 and, for every stratum any sample gets, its
   path, size, sha256 and the samples it applies to; the command prints how
   many strata the common selectors and each sample get. Run again unchanged,
   it rewrites nothing; a pins file that differs from what the strata give now
   is replaced only with `--force` (`STRATIFICATION_PINS_EXIST`), and one that
   cannot be written is `STRATIFICATION_PINS_UNWRITABLE`. `verify` instead of
   `pin` checks every sample the set lists without writing;
   `--machine-config` names the machine configuration.

Verifying a set -- `verify`, or a runner that uses it -- refuses: a source
whose `reference` is not the runs' (`STRATIFICATION_SOURCE_REFERENCE_MISMATCH`);
a sample of the run the set does not list (`STRATIFICATION_SET_SAMPLE_MISSING`)
or that gets no stratum (`STRATIFICATION_SET_SAMPLE_EMPTY`); no pins file
(`STRATIFICATION_PINS_MISSING`) or a malformed one -- a missing, repeated or
unknown header line, other columns, a row with another number of fields, a
size that is not a whole number or a sha256 that is not one
(`STRATIFICATION_PINS_INVALID`); a selection that resolves to other strata,
paths, samples, order, set name or source than the pins record
(`STRATIFICATION_SELECTION_CHANGED`); an index or stratum file that is absent
or whose size or sha256 is not the pinned one (`STRATIFICATION_PIN_MISMATCH`);
and a file that cannot be read (`STRATIFICATION_FILE_UNREADABLE`). A stratum
whose content changed is a different experiment: restore the file, or re-pin
deliberately and commit the new pins.

## GIAB regions

### Stratified evaluable BEDs

The legacy tool for strata: `build_stratification_beds.py` intersects a
sample's confident BED with each stratum of a stratification config and
writes the results as BEDs of their own, with a `stratifications.json` of
schema `giab-stratifications-v1`. The coverage benchmark does not read them:
its per-stratum accuracy comes from hap.py itself, given a
[stratification set](#stratification-sets), which is the mechanism for strata
going forward.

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

### Downsampled alignments: one pass per sample and seed

`snp_pipeline.coverage_single_pass` is the toolkit's one way of drawing
downsampled alignments: every target coverage of one source alignment and one
seed, from a single read of the source, restricted to a regions BED. The
coverage robustness runner and the repeatability runner call it for the
alignments they find missing
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#calling-the-downsampled-matrix));
it also runs on its own, in the container, from the study root:

```bash
podman exec --workdir /workspace snp-pipeline-dev \
  uv run python -m snp_pipeline.coverage_single_pass \
  --source-alignment <source.bam> \
  --reference-fasta <reference.fa> \
  --regions-bed <calling.bed> \
  --sample-id <sample> \
  --seed 42 \
  --output 5=<dir>/<sample>.5x.seed42.cram \
  --output 10=<dir>/<sample>.10x.seed42.cram \
  --source-coverage-record <results>/coverage_alignments/source_coverage/<sample>.json \
  --decode-threads 4 --encode-threads 2 --memory-gb-per-output 1
```

Every option but `--measure-only`, `--no-slot` and `--force` is required, and
none has a default: the targets, the seed, the threads and the memory come
from whoever runs it. Nothing about the genome, its contig names or the file
names is assumed: each `--output TARGET=PATH` names a target mean coverage and
the `.cram` it is drawn into, and seeds run from 0 to 2^31-1 (samtools
truncates a larger one, so two seeds would draw alike;
`DOWNSAMPLING_SEED_INVALID`). `scripts/build_coverage_crams.sh` runs the same
module from where it is called, with the same options. `snp_pipeline.coverage`
keeps only the helpers drawing and its readers share (bedcov parsing, labels,
the target and seed rules); run as a module, it says where drawing went.

**Why one read is enough.** `samtools view -s SEED.FRAC` keeps a read when a
hash of its name and SEED falls below FRAC, so for one seed the reads a lower
fraction keeps are a subset of those a higher one keeps: 5x ⊂ 10x ⊂ 20x for
seed 42, and a template keeps or loses both mates together.
`tests/test_coverage_single_pass.py` checks this nesting on a synthetic BAM.
The pass is therefore

1. one producer, `samtools view -u -M -L <regions> -s SEED.FMAX <source>`:
   the source's index is iterated over the BED (not the whole file streamed),
   so only the reads over the BED are drawn (`read_selection: regions_bed`),
   and what no target keeps is dropped at once (FMAX is the largest fraction);
2. `samtools reheader` giving the stream the source's header with
   `@HD SO:coordinate` and a `@PG` line naming the pass (its region selection
   and `-s FMAX`, which the replaced header's own `@PG` would have said);
3. a tee to one writer per target, `samtools view -s SEED.FRAC -C -T <ref>
   --write-index`.

Per target, the CRAM holds exactly the records one separate
`samtools view -M -L <regions> -s SEED.FRAC <source>` would, in the same order:
the same test compares them record for record. The outputs that came from one
read form a **single-pass group**, which each output's record names.

**Coverage** is the `samtools bedcov` depth sum (default read filters,
deletions and reference skips counted) over the regions BED, merged first so
an overlapping or repeated base counts once, divided by its bases -- every
base, N gaps included. The fractions come from the source's coverage over the
BED; a target above it is refused before anything is written
(`TARGET_COVERAGE_UNAVAILABLE`). The source is measured once and kept in
`--source-coverage-record` (`source-coverage-v1`); later groups reuse it while
it names the same source and reference (size and modification time), BED
(sha256) and samtools version, and measure again otherwise, one group at a
time under a lock. `--measure-only` only does that and checks every target.
Measurements run as several `bedcov` processes over groups of whole contigs,
summed in Python integers, which is exactly one `bedcov` over the merged BED.

**Every output** is a CRAM with `@HD SO:coordinate` and an `M5` on every `@SQ`,
whatever the source's header says. The records are in coordinate order because
`-M` returns them in the indexed source's order (an index can only be built for
a coordinate-sorted alignment), and htslib's CRAM encoder writes the `M5` of
each reference sequence. Both are checked on every output before it is
committed (`COVERAGE_OUTPUT_HEADER_INVALID`). A source without an index is
refused (`COVERAGE_SOURCE_INDEX_MISSING`), as is a BED contig the source's
header lacks (`COVERAGE_REGIONS_CONTIG_UNKNOWN`). Beside each `<name>.cram` are
its `.crai` and its coverage record `<name>.coverage.json`
(`coverage-preparation-v2`, below).

**Resuming.** Each output is written under a hidden `.partial` name, indexed,
checked and measured, then its record, index and CRAM are renamed into place,
the CRAM last: a CRAM that exists is complete, and an interrupted pass leaves
nothing that looks complete. An output is

- *complete* -- CRAM, index and a v2 record whose plan fields match, and the
  CRAM the size its record says: reused;
- *missing*, or *partial* -- no CRAM but its index or record, or a CRAM
  without its index: drawn, with the group's other missing outputs, in one
  pass;
- *mismatch* -- a v2 record that says it was drawn otherwise: refused
  (`COVERAGE_OUTPUT_MISMATCH`) unless `--force`;
- *foreign* -- a CRAM and index without a v2 record (drawn before the single
  pass): refused the same way; the runners reuse such alignments as they
  always did.

The plan fields name the inputs by content and stat, never by path, so a path
spelled relative or absolute, or seen from the host or the container, is the
same plan. Two passes never write one output at once (`COVERAGE_OUTPUT_BUSY`);
stale partials and scratch directories of a killed pass are swept under each
output's lock. Under `--force` an output's old files stay until the new ones
are committed, so the disk must hold both meanwhile. Writes that fail -- a
lock, a scratch directory, a rename -- are `COVERAGE_OUTPUT_UNWRITABLE`.

**Resources.** A group uses `--decode-threads`, plus `--encode-threads` per
output (the `reheader` and the tee copy the already-thinned stream), and as
many `bedcov` processes when it measures. It reserves that many threads and
`--memory-gb-per-output` per output as a caller slot, in its own process,
around the work -- not when everything is already complete; `--no-slot`
reserves none. Memory scales with the outputs because each is one CRAM writer
(about 250 MB resident each was measured on whole-genome data), so a share per
output, with margin, also covers the producer, the `reheader` and the tee.
SIGTERM and SIGINT stop every child process and remove what was being
written; the children also die with the process (PR_SET_PDEATHSIG).

#### The coverage record, `coverage-preparation-v2`

| Field | What it says |
| --- | --- |
| `schema_version`, `sample_id`, `read_selection` (`regions_bed`), `regions_bed_sha256`, `source_size_bytes`, `source_mtime_ns`, `reference_size_bytes`, `reference_mtime_ns`, `downsampling_seed`, `target_coverage` | the plan fields, compared on resume |
| `regions_bed`, `regions_bases`, `coverage_definition` | the BED as given, its merged bases, and what coverage means |
| `source_alignment`, `source_coverage`, `source_depth_sum`, `source_coverage_record`, `source_coverage_measured_utc` | the source and its measured coverage |
| `reference_fasta` | the reference as given |
| `sampling_fraction`, `samtools_subsample_argument` | the draw |
| `achieved_coverage`, `achieved_depth_sum`, `achieved_coverage_method` | the output measured over the same BED |
| `output_format`, `output_alignment`, `output_index`, `output_size_bytes` | the output |
| `header` | its sort order and why, `@SQ` lines with `M5`, the pass's `@PG` id |
| `single_pass_group` | `group_id`, `source_reads: 1`, the prefilter `-s` argument, and every output of the pass |
| `resources` | decode and encode threads, memory per output, the threads and memory reserved, the measurement workers |
| `tool_versions`, `commands`, `started_utc`, `finished_utc` | samtools and htslib, each command (scratch files named by what they held), when |

Migration from earlier records. `coverage-preparation-v1` (the old per-cell
`snp_pipeline.coverage`) and `coverage-regional-cram-v1` (the retired
`prepare_giab_regional_coverage_crams.sh`) stay readable: `regions_bed` is
where the runners' check of the regions an alignment was drawn over reads it,
and their alignments are reused as foreign ones. In v2, `covered_bases` is
`regions_bases` (the merged BED's bases), the source's and the output's depth
sums are `source_depth_sum` and `achieved_depth_sum`, `output_cram` is gone
(`output_alignment` names the file, `output_format` its format), `threads` is
`resources`, `pass_id` is `single_pass_group.group_id`, and the plan identity
fields and `read_selection` are new. Records of the retired regional script may
hold 2147483647 in `covered_bases`, `source_depth_sum` and
`achieved_depth_sum`: it summed them in awk, and an awk that prints integers
through a 32-bit C int (mawk 1.3.4-20200120's `%d`) clamps them. Its
`achieved_coverage`, a floating-point division, is not affected. v2 sums in
Python integers, exactly.

The single pass replaces the regional script: drawn over a sample's
`confident_bed`, it keeps the same reads (those over the BED), at a coverage
measured over it, with a v2 record.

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
