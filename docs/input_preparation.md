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
run config's calling regions name (`regions.calling`, or v1's `calling_regions`),
before anything is written. The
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
run config calls over it with `regions.calling: <name>` (v1: `calling_regions: <name>`)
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
   (`stratification-set-v1`, or `-v2` below): its `name` (a directory name),
   the `source` it selects from, `common` selectors for every sample, under `samples` each
   sample's own selectors keyed by sample id, and the `pins` file beside it.
   A selector is a `directory` of the index's paths (every stratum under it,
   by whole path components), an exact `id`, an `id_glob` (`fnmatch`,
   case-sensitive), or a `directory` with an `id_glob`; any of them may add a
   `group: <label>`, a sub-family the dashboards list what it selects under
   (beside the family, the first directory of each stratum's path). A label
   selects nothing and is not pinned: adding one changes no pin, in v1 and v2
   alike. A sample's strata are
   the common ones and its own, in the index's order; another sample's are
   never applied to it. Every sample a run uses the set for must be listed
   (an empty list for one with only the common strata).

   A `stratification-set-v2` set is a v1 set that may add `sampling`: the
   strata [region sampling](#sampling-detail-regions) partitions its frame
   by, keyed by stratum id, each with a `priority` (an integer from 1, unique;
   1 takes its bases first), required:

   ```yaml
   schema_version: stratification-set-v2
   # name, source, common, samples and pins as in v1
   sampling:
     <stratum id>: {priority: 1}
     <stratum id>: {priority: 2}
   ```

   How many cells a stratum's booster draws is not the set's: it belongs to a
   draw design, given to the sampler (`--cells-per-draw`) and recorded in its
   draw set, so two designs can share one set. A sampling stratum must be one
   every sample of the set gets -- in practice a common one -- because one
   frame and one draw serve every sample. A stratum the set selects but
   `sampling` leaves out is reported by hap.py only. `sampling` changes no
   file and no selection, so it is not pinned: a v1 set rewritten as v2 keeps
   its pins, and the draws made with it record the set file's sha256 instead.
   Without `sampling` (or with it `null` or `{}`) a v2 set is a v1 set.

   Refused when the set file is read: no such file
   (`STRATIFICATION_SET_MISSING`); a file that is not a mapping, a missing or
   unknown key, another `schema_version`, a `name` that is not a directory
   name, a sample id with whitespace or a comma, and a `pins` that is
   absolute or the set file itself (`STRATIFICATION_SET_INVALID`); and a
   selector of another shape (`STRATIFICATION_SELECTOR_INVALID`); `sampling`
   in a v1 set (`STRATIFICATION_SET_INVALID`); a `sampling` that is not a
   mapping, a key that is not a stratum id (blank or whitespace), an entry
   without exactly `priority` (a `cells_per_draw` is refused, pointing to
   `--cells-per-draw`), a priority that is not an integer from 1, or an entry
   named `rest`, the partition's remainder
   (`STRATIFICATION_SAMPLING_INVALID`); and two sampling strata of one priority
   (`STRATIFICATION_SAMPLING_PRIORITY_DUPLICATE`). Refused when
   it is resolved against the index: a source the machine does not declare
   (`MACHINE_CONFIG_STRATIFICATION_SOURCE_UNKNOWN`), a selector that selects
   nothing (`STRATIFICATION_SELECTOR_MATCHES_NOTHING`, naming it), a stratum
   selected twice for one sample (`STRATIFICATION_SELECTION_DUPLICATE`), a
   selected id hap.py uses itself (`*`, `CONF`, `TS_contained`,
   `TS_boundary`; `STRATIFICATION_ID_RESERVED`), and a selected id with
   whitespace or any of `, : ; = |`, which hap.py cannot carry intact
   (`STRATIFICATION_ID_INVALID`); and a sampling stratum no selector selects
   (`STRATIFICATION_SAMPLING_STRATUM_UNSELECTED`) or that some sample of the
   set does not get (`STRATIFICATION_SAMPLING_STRATUM_NOT_COMMON`).

3. **The pins**, written from the study root, then committed:

   ```bash
   uv run python -m snp_pipeline.benchmark.stratification_set pin config/<set>.yaml
   ```

   The pins file (`stratification-pins-v1`) records the set's name, its
   source, the index's sha256 and, for every stratum any sample gets, its
   path, size, sha256 and the samples it applies to; the command prints how
   many strata the common selectors and each sample get, and the sampling
   strata by priority. Run again unchanged,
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

## Sampling detail regions

Per-variant tables cannot cover a whole genome for every run, so they cover a
sample of it: a *detail region set*, drawn so that what is measured inside it
generalizes to the whole. `build_region_sample.py` draws such sets
reproducibly, from seeds and pinned inputs, and writes what a study pins (the
module is `snp_pipeline.benchmark.region_sampling`).

### Concepts

- **Tiles.** Each selected contig of the reference's `.fai` is cut into tiles
  of `--window-bp` bases on a grid anchored at 0; the last tile of a contig
  ends at the contig's end.
- **Frame.** The bases a sample may come from: the intersection of one or
  more frame BEDs, minus any exclude BEDs, on the selected contigs. A tile is
  *eligible* when at least `--min-frame-bp` of its bases (default 1: any
  overlap) are frame. A tile lying in a gap of the frame is never drawn.
- **Draws.** For each `--seed`, one
  `numpy.random.Generator(PCG64(seed)).permutation` of the eligible tiles,
  listed in `.fai` contig order and then by start. A draw keeps the first
  `--count` tiles of it, or the first tiles whose frame bases reach
  `--target-bp`. Its tile BED lists them sorted by `.fai` order, then start.
- **Nesting.** For one seed, a smaller draw is the start of a larger one: the
  first N tiles are among the first M. Adding tiles to a study never replaces
  the ones it has.
- **Independent draws.** Draws of different seeds are independent samples of
  one frame, so they may overlap: with n of N tiles each, two draws share
  about n²/N tiles. The spread between independent draws estimates a single
  draw's sampling variance without bias; consecutive blocks of one
  permutation would be negatively correlated. Adding a seed changes no
  existing draw.
- **Partition and cells.** The frame is split into disjoint *parts*. With
  `--strata`, a stratification set whose `sampling` block names strata (see
  [stratification sets](#stratification-sets)), the stratum of priority 1
  takes its bases of the frame, each next one what is left of its own, and
  the frame no sampling stratum claims is `rest`; without `--strata` the
  whole frame is `rest`. A *cell* is one tile's bases in one part, so a cell
  lies in the frame, and a tile overlapping several parts is split into
  several cells. The cells of part h are those of eligible tiles with at
  least one base in it: N_h of them.
- **Boosters.** Per draw, each sampling stratum given `--cells-per-draw
  <id>=<n_h>` with n_h > 0 draws n_h of its cells with a permutation of its
  own, seeded with `SeedSequence([seed, crc32(stratum id), 1])`: independent
  of the tile draw, of the other strata and of the other seeds. The last word
  tags the stream as a booster's: numpy pads entropy with zeros, so without it
  a stratum id whose crc32 is 0 would replay the tile stream; with it, and
  seeds below 2^32, no seed and no id can. Adding a booster changes no tile
  draw. Booster sizes are the draw design's, not the stratification set's.
- **Inclusion probabilities.** A cell is in a draw when its tile is (with
  probability f0 = n/N) or its booster picks it (f_h = n_h/N_h), so every
  cell of part h has π_h = 1 − (1 − f0)(1 − f_h), and every `rest` cell
  π = f0. Both fractions are the realized ones. With `--target-bp`, n itself
  is random, so n/N approximates π (its error is O(1/N)). Pooled over
  independent draws d, a cell of part h has π = 1 − Π_d (1 − π_{h,d}).
- **Estimation domain.** What a draw estimates over is its sampled cells ∩
  frame, which its `inclusion.tsv` lists with each cell's part and π. The
  tile BED holds whole tiles, for browsing and for SSR loci; a tile's bases
  outside the frame have no π and belong to no estimate. A weighted estimate
  (overall, or a domain that spans parts) weights each inclusion row's counts
  by 1/π; one within a part is a plain ratio of its rows' counts; a plain
  ratio over the tile draw alone reads the rows drawn through their tile
  (`in_tiles`), whose π is f0. A cell drawn through its tile and its booster
  is one row, counted once. Each sample's runs read a draw ∩ its confident
  BED. A census a draw is compared against (CI coverage) must be over the
  same frame: the coverage runner's census pseudo-draw counts every cell of
  every eligible tile from each run's hap.py VCF
  ([giab_coverage_benchmark.md](giab_coverage_benchmark.md#the-census-pseudo-draw)),
  not hap.py over the whole confident BED.
- **Variance** (as built in the coverage runner's estimates). The cells of
  one drawn tile are included together: two cells of one tile in parts h and
  k have the joint probability π_hk = f0 + (1 − f0) f_h f_k. Conditioning on
  the tile draw splits the variance into a tile part, the drawn tiles
  resampled together with the finite-population correction √(1 − f0) on
  each cell's (1 − f_h)·y/π_h, and a part per booster, its cells resampled
  within their stratum with √(1 − f_h)
  ([giab_coverage_benchmark.md](giab_coverage_benchmark.md#weighted-estimates-and-their-intervals)).
  In `rest` the correction is √(1 − π); a census part contributes nothing,
  and a part of a single unit (one drawn tile, a booster of one cell) leaves
  what it touches without an interval.
- **Draw set.** `--draw-set <name>.yaml`, written with the draws, records the
  design and every file (below). A draw's label, the `region_draw` value its
  tables carry, is `<draw set name>/d<seed>`, so two draw sets -- a
  genome-wide one and a denser one of one contig, say -- never share a label.
- **Allocation.** `count` gives each part's N_h before sizes are chosen;
  `allocate` turns tier-1 per-stratum rates into the `--cells-per-draw` a
  target half-width needs.
- **Legacy interval draws.** `interval` samples whole lines of a BED with
  Python's `random.Random(seed).sample`, as region sets were drawn before
  grids, so their provenance is a command that reproduces them.

BEDs may be plain or gzip (or bgzip) everywhere: a file whose first two bytes
are gzip's magic is read decompressed, whatever its name, and any other as
plain text, whatever its name. A region file's pin is the sha256 of the file
as stored.

### Grid draws

```bash
uv run python ../snp_caller_benchmark/scripts/build_region_sample.py grid \
  --reference <reference name> \
  --contig-regex '<regex>' \
  --window-bp <bases> \
  --frame-interval <frame interval name> \
  --seed <seed> --seed <seed> --seed <seed> \
  --count <tiles> \
  --name '<prefix>.seed{seed}.n{n}' \
  --output-dir data/intervals/<draws> \
  --draw-set config/region_draws/<draw set>.yaml
```

The reference is `--reference <name>`, a `references` entry of the machine
configuration whose `.fai` is beside its fasta, or `--fai <path>`. Contigs
are selected as for [a calling BED](#a-calling-bed-of-whole-contigs), with
exactly one of `--contigs <name> [<name> ...]` or `--contig-regex`; there is
no default selection, window, seed, size or name. The frame is one or more
`--frame-interval <name>` (an interval of the machine configuration) or
`--frame-bed <path>`, intersected; `--exclude-interval` and `--exclude-bed`
take bases out. Frame BEDs must be sorted (each contig's intervals together,
by start; contigs in any order) and must not overlap themselves; exclude
BEDs may. A frame BED given by path is recorded with the interval name the
machine configuration gives the same file, when one does. `--machine-config`
names the machine configuration (default: `SNP_PIPELINE_CONFIG`, then
`config/machine.local.yaml`); it is read only when a name needs it.

`--seed` is repeated, once per draw, each an integer from 0 to 2^32 − 1;
`--primary-seed` names the primary draw (default: the first). `--target-bp
<bases>` instead of `--count` sizes each draw by frame bases. `--name` is
each draw's tile BED name without `.bed`, a template of `{seed}` (required)
and `{n}` (the draw's tiles). `--draw-set` is the draw set file; its name
without `.yaml` is the draw set's name.

### Strata boosters

```bash
uv run python ../snp_caller_benchmark/scripts/build_region_sample.py count \
  --reference <reference name> --contigs <contig> <contig> --window-bp <bases> \
  --frame-interval <frame interval name> \
  --strata config/stratifications/<set>.yaml

uv run python ../snp_caller_benchmark/scripts/build_region_sample.py grid \
  --reference <reference name> --contigs <contig> <contig> --window-bp <bases> \
  --frame-interval <frame interval name> \
  --seed <seed> --count <tiles> --name '<prefix>.seed{seed}.n{n}' \
  --strata config/stratifications/<set>.yaml \
  --cells-per-draw <stratum id>=<cells> --cells-per-draw <stratum id>=<cells> \
  --cells-name '<prefix>_cells.seed{seed}.{stratum}.n{n}' \
  --output-dir data/intervals/<draws> \
  --draw-set config/region_draws/<draw set>.yaml
```

`count` takes the reference, contig, window, frame and `--strata` options of
`grid`, writes nothing, and prints a TSV with one row per part (by priority,
then `rest`): `stratum_id`, `priority` (`NA` for `rest`), `population_cells`
(N_h), `population_bases`, and the frame's `eligible_tiles` and
`eligible_frame_bases`.

In `grid`, the set is verified against its pins first, as a runner verifies
it. When the reference is given by name and the set's stratification source
declares the `reference` its strata are coordinates of, the two must be the
same. `--cells-per-draw <id>=<n>`, repeated, sizes a sampling stratum's
booster; a sampling stratum without one gets none (it still takes its part
of the frame), and n_h equal to its N_h takes the stratum whole (π_h = 1).
A booster of one cell of several is refused when drawn
(`REGION_SAMPLE_CELLS_INVALID`): a sample of one unit has no estimable
variance, so no estimate it touches would get an interval; ask for 0 or at
least 2.
`--cells-name` names each booster's BED, a template of `{seed}` and
`{stratum}` (both required; `{stratum}` is the full stratum id) and `{n}`
(its cells); it is required only when a booster is drawn.

### The inclusion table

Every draw writes `<draw set>.d<seed>.inclusion.tsv` beside its BEDs, with or
without strata: one row per interval of every sampled cell -- of the drawn
tiles, in every part including `rest`, and of the boosters -- sorted by
`.fai` order then start, with the columns `contig`, `start`, `end`,
`tile_start`, `sampling_stratum`, `in_tiles` and `in_booster` (`true` or
`false`; at least one is `true`) and `inclusion_probability` (π, as Python
writes a float). The rows never overlap and never are empty, so a variant's
position finds its cell, its part and its weight. It is named after the draw
set, so two designs over one tile draw (with and without boosters, say) keep
their own tables and share the tile BED.

### Allocating booster cells

```bash
uv run python ../snp_caller_benchmark/scripts/build_region_sample.py allocate \
  --accuracy-by-stratum <tables>/accuracy_by_stratum.tsv \
  --draw-metadata data/intervals/<draws>/<draw set>.d<seed>.inclusion.metadata.json \
  --metric fnr --variant-type INDEL --filter-mode PASS \
  --half-width <fraction> --rho <rho> --rho <stratum id>=<rho> \
  --mw <stratum id>=<mw> \
  --coverage <coverage>
```

It reads a tier-1 per-stratum accuracy table (`accuracy-by-stratum-v1`) and
the inclusion metadata of a draw made with `--strata` (booster sizes at 0 are
enough), and prints a TSV with one row per sampling stratum. Per stratum,
over the table's rows that pass the filters (`--variant-type`,
`--filter-mode`, and optionally `--caller`, `--sample`, `--coverage`,
`--region-stratum`), pooled -- so without filters, over every caller, sample,
coverage and run of the table:

- the rate p: `fnr` is fn / (truth_tp + fn), `fdr` is fp / (query_tp + fp).
  With fewer than `--min-errors` errors (default 5) the observed rate is not
  used but the upper end of its Wilson interval at `--confidence` -- about
  3.84/total with no error, near the rule of three -- and `--rate
  <id>=<p>` gives a prior that always takes precedence; `rate_source` says
  which (`observed`, `upper_bound`, `prior`). A stratum with no error is never
  sized as if its rate were exactly 0;
- the yield per cell y: the stratum's variants of that count per confident
  base (`stratum_confident_bases`), times its cells' mean frame bases;
- m_w = Σx²/Σx over the stratum's cells, x a cell's count of the metric's
  denominator variants: `--mw <id>=<m_w>` (measured), computed from
  `--cell-counts <tsv>` (columns `stratum_id` and `count`, one row per cell),
  or by default 1 + y, cells' counts taken as Poisson (`mw_source`);
- the design effect deff = 1 + (m_w − 1)·ρ, ρ the intra-cell correlation of
  errors, `--rho <ρ>` for every stratum and `--rho <id>=<ρ>` for one (every
  sampling stratum needs one);
- the variants needed V = deff·p(1 − p)·(z/h)², z for `--confidence`
  (default 0.95) and h the target `--half-width` (a fraction: 0.005 is
  ±0.5 points), and the cells needed m = ⌈V/y⌉;
- `cells_per_draw`: 0 when the tiles already give f0·N_h ≥ m cells;
  otherwise ⌈N_h·(1 − (1 − m/N_h)/(1 − f0))⌉, never fewer than 2, so that
  the draw's cells of the stratum, N_h·π_h, reach m; and N_h, a census marked
  `census true`, when m
  exceeds `--census-fraction` (default 0.5) of N_h.

`half_width` is what the allocation achieves (0 for a census, which has no
sampling variance). No finite-population correction is applied, so the other
half-widths are conservative. The rates are hap.py's for each whole stratum,
while a sampling stratum's cells exclude higher-priority strata; the two
differ where strata overlap. One call sizes one metric of one variant type:
over several metrics, types or coverages, a design needs the largest size,
which the caller takes. Truth compared with itself has no error, so it gives
densities, not rates: allocate needs prior rates (`--rate`) until callers'
tier-1 rates exist. Pass the sizes chosen to `grid` as `--cells-per-draw`.

### Legacy interval draws

```bash
uv run python ../snp_caller_benchmark/scripts/build_region_sample.py interval \
  --bed data/intervals/<regions>.bed \
  --seed <seed> --count <lines> \
  --name '<regions>.random_{n}.seed{seed}' \
  --output-dir data/intervals
```

Per seed, `random.Random(seed).sample(lines, count)` over the BED's interval
lines (all but blank, `#`, `track` and `browser` lines), written as they are,
sorted by the input's contig order (first appearance), start, end and line.

### Outputs and metadata

Every BED -- a draw's tiles, a booster's cells, a legacy draw -- has three
columns (a legacy draw keeps its lines' columns) and a `<name>.metadata.json`
beside it, of schema `region-sample-v1`; so does each inclusion table
(`<draw set>.d<seed>.inclusion.metadata.json`). Each records only what its
file depends on:

- a **tile BED's**: the file's role (`tiles`), sha256 and extent; the `.fai`
  (its reference name when given by name, path and sha256); the window, the
  contig selection rule and the count and sha256 of the selected contig list
  (each name and a newline); every frame and exclude BED (interval name, path,
  sha256), `--min-frame-bp`, the frame's bases and eligible tiles; the
  generator and numpy's version; `--count` or `--target-bp`; and the draw:
  its seed, tiles, tile bases, frame bases, the rank of its last tile in the
  permutation (n − 1), and f0. No strata and no draw set: adding boosters
  later rewrites nothing of the tiles;
- a **cell BED's**: the same design, the stratification set (path, sha256,
  name, source, its source's reference, pins sha256, sampling priorities),
  and its stratum: id, priority, BED and sha256, N_h and their bases, and the
  booster's seed entropy, cells and fraction;
- an **inclusion table's**: the whole design of the draw -- the draw set's
  name, the draw's label, its tile BED by name and sha256, f0 -- and, per
  part in priority order, its stratum's BED, `priority`, `cells_per_draw`,
  N_h, their bases and Σ bases², the cells its tiles gave, the booster's seed
  entropy, cells, fraction and BED, and π_h.

A legacy draw's metadata records the input BED and its sha256, the
generator, Python's version, the seed and the count. Paths in metadata are
absolute.

The **draw set** (`region-draw-set-v1`), which a study keeps in git, records
its `name`; the `directory` of its files; the reference (name, `.fai` path,
sha256); the grid (window, contig selection, contigs' count and sha256,
tiles); the frame (each BED's interval name, path and sha256, the excludes,
`min_frame_bp`, the frame's bases and eligible tiles N); the generators and
numpy's version; the selection; the name templates; the stratification set
(path, sha256, name, source, reference, pins sha256, sampling priorities);
per part its priority, `cells_per_draw`, N_h and bases; and per draw
`d<seed>` its seed, label, tile BED (name, sha256, n), the rank of its last
tile, f0, inclusion table (name, sha256, rows), cell BEDs (name, sha256,
cells) and each part's π; and the `primary` draw. Its paths are relative to
the draw set file.

On stdout, `grid` and `interval` print the `config/intervals.manifest.yaml`
entry of every BED they wrote, indented to sit under `intervals:`; a summary
goes to stderr.

Outputs are written as one set: each file goes to a temporary file beside
its target first, and only when all are written is each renamed into place.
If a rename fails, the files already replaced are put back and the new ones
removed. What cannot be undone is a crash of the process or the machine
between two renames; the next run, which compares every output, says which
files differ. An output that exists with the same bytes is left alone. A
BED, an inclusion table, or a metadata file or draw set whose content
differs is refused, before anything is written, unless `--force` replaces
it. A metadata file or draw set that differs only in provenance -- input
paths, the interval names given to inputs, numpy's or Python's version -- is
rewritten, and the summary says so.

### Verifying a draw set

```bash
uv run python ../snp_caller_benchmark/scripts/build_region_sample.py verify \
  --draw-set config/region_draws/<draw set>.yaml
```

`verify` reads the draw set, checks that every file it pins -- each draw's
tile BED, cell BEDs and inclusion table, the `.fai`, the frame and exclude
BEDs and the stratification set -- exists and has its sha256, then draws it
again from those inputs, in memory, and compares every file and the record.
In code, `load_draw_set` reads and checks a draw set and `verify_draw_set`
checks its files; a stage that reads a draw set calls them. The coverage
runner, given one as a v2 run config's `regions.detail`, also checks it
against the run's dataset -- its reference, its tiles against the grid, its
inclusion rows against the frame, and the frame against every sample's
confident BED -- without redrawing it
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#detail-draws-tier-2)).

numpy does not promise one permutation across versions. A draw is therefore
made in the study's environment, its numpy version is recorded, and the
toolkit's tests hold the streams' first values literally, so a numpy that
draws differently fails them before it redraws anything. `verify` says which
numpy drew a set and which redrew it; a redraw that differs is a different
experiment, pinned deliberately or not at all.

### Refusals

Before anything is written:

- the reference (`CONTIG_BED_FAI_INVALID` for a `.fai` that cannot be read
  or is malformed, `MACHINE_CONFIG_REFERENCE_UNKNOWN`) and the contig
  selection (`CONTIG_BED_SELECTION_MISSING`, `CONTIG_BED_CONTIG_UNKNOWN`,
  `CONTIG_BED_SELECTION_EMPTY`, `CONTIG_BED_REGEX_INVALID`), as for a
  calling BED;
- a malformed or unreadable BED (the `STRATIFICATION_BED_*` codes of
  `load_bed`, a damaged gzip included); a frame BED that is not sorted
  (`REGION_SAMPLE_BED_UNSORTED`) or whose intervals overlap
  (`REGION_SAMPLE_BED_OVERLAPPING`); a frame, exclude or stratum BED with a
  contig the `.fai` lacks (`REGION_SAMPLE_CONTIG_UNKNOWN`) or an interval
  past a contig's end (`REGION_SAMPLE_INTERVAL_BEYOND_CONTIG`); an interval
  name the machine does not declare (`MACHINE_CONFIG_INTERVAL_UNKNOWN`);
- a frame with no eligible tile (`REGION_SAMPLE_FRAME_EMPTY`), more tiles
  than it has (`REGION_SAMPLE_COUNT_EXCEEDS_FRAME`; for `interval`, more lines
  than the BED has) or more bases (`REGION_SAMPLE_TARGET_EXCEEDS_FRAME`);
- a window that is not positive (`REGION_SAMPLE_WINDOW_INVALID`), a count or
  target below 1 (`REGION_SAMPLE_COUNT_INVALID`), no seed, a seed outside
  0 to 2^32 − 1, a repeated one, one that is not an integer, or a primary
  seed that is not one of them (`REGION_SAMPLE_SEEDS_INVALID`);
- conflicting or missing options (`REGION_SAMPLE_OPTIONS_CONFLICT`): both or
  neither of `--fai` and `--reference`, of `--count` and `--target-bp`; a name
  of the machine configuration without one; no frame; `--min-frame-bp`
  outside 1 to the window; `--cells-per-draw` or `--cells-name` without
  `--strata`; a booster without `--cells-name`;
- a booster size that is not `<id>=<integer >= 0>`
  (`REGION_SAMPLE_CELLS_INVALID`), for a stratum the set does not sample
  (`REGION_SAMPLE_CELLS_STRATUM_UNKNOWN`), or above its N_h
  (`REGION_SAMPLE_CELLS_EXCEED_STRATUM`);
- a name template with another field, without a required one, or that
  renders something other than a file name, and a draw set file that is not
  `<name>.yaml` (`REGION_SAMPLE_NAME_INVALID`); two outputs of one name
  (`REGION_SAMPLE_NAME_COLLISION`);
- a set without sampling strata (`REGION_SAMPLE_STRATA_WITHOUT_SAMPLING`), a
  set that does not verify against its pins (the `STRATIFICATION_*` codes),
  and a stratification source of another reference than the one named
  (`REGION_SAMPLE_REFERENCE_MISMATCH`);
- an output whose content differs without `--force`
  (`REGION_SAMPLE_OUTPUT_EXISTS`), or one that cannot be written
  (`REGION_SAMPLE_OUTPUT_UNWRITABLE`).

`verify` refuses a draw set that cannot be found (`REGION_DRAW_SET_MISSING`)
or is of another schema or shape (`REGION_DRAW_SET_INVALID`), files it pins
that are missing (`REGION_DRAW_SET_FILE_MISSING`) or changed
(`REGION_DRAW_SET_CHECKSUM_MISMATCH`), each listed, and a redraw that differs
(`REGION_DRAW_SET_REDRAW_DIFFERS`).

`allocate` refuses options out of range or not finite, a value for a stratum
the draw does not sample, a stratum without ρ, m_w given twice
(`REGION_ALLOCATION_OPTIONS_INVALID`); a cell count table it cannot use
(`REGION_ALLOCATION_CELL_COUNTS_INVALID`); filters that leave no row
(`REGION_ALLOCATION_NO_ROWS`), a sampling stratum with no row
(`REGION_ALLOCATION_STRATUM_MISSING`), metadata without sampling strata
(`REGION_ALLOCATION_NO_STRATA`), metadata of another schema, of another file
than an inclusion table, or with a malformed partition
(`REGION_ALLOCATION_METADATA_INVALID`), and a table it cannot read
(`REGION_ALLOCATION_TABLE_INVALID`, or the accuracy table's own refusal).

### Pinning a draw in a study

A study keeps the commands that drew its regions and the draw set they
wrote, in git, and pins the BEDs like any other region file: paste each
printed manifest entry under `intervals:` in `config/intervals.manifest.yaml`
and declare each file under `intervals.<name>` in the machine configuration.
The inclusion tables are pinned by the draw set. A draw whose checksum
changes -- another frame, `.fai`, window, seed, size, set, booster size or
numpy permutation -- is a different experiment.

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

### Whole contigs or a BED's regions of one alignment, as a header-fixed CRAM

`build_region_cram.py` (`snp_pipeline.region_cram`) copies the records of some
contigs, or of a BED's regions, out of one indexed BAM or CRAM into an indexed
CRAM against a given reference: a chromosome of a whole-genome alignment, for
a pilot on it, or the source of a downsampled matrix over it. The copy has the
header every consumer here expects, whatever the source's said: `@HD
SO:coordinate` (pvc refuses an alignment without it), an `M5` on every `@SQ`
(htslib's CRAM encoder adds them), the source's `@RG` lines, and a `@PG` line
naming the pass; every other header byte is the source's, unchanged. Unlike
`extract_cram_regions.py` (below), which extracts one BED from every CRAM of a
directory, it copies one alignment, BAM or CRAM, by whole contigs or a BED,
and records and checks the copy. It runs wherever samtools is: on the host
with `uv run`, as here, or in the container through `podman exec
snp-pipeline-dev`, from the study root either way:

```bash
uv run python ../snp_caller_benchmark/scripts/build_region_cram.py \
  --source-alignment <sample>.bam --reference-fasta <reference.fa> \
  --contigs <name> \
  --output data/<dir>/<sample>.<name>.cram --sample-id <sample> \
  --decode-threads 3 --encode-threads 6
```

- What is copied: every record the source's index returns over the selection
  (`--contigs NAME [NAME ...]`, or `--regions-bed BED`; exactly one;
  `samtools view -M -L`: each record once, in coordinate order), whatever its
  flags -- secondary, supplementary, duplicate and placed-unmapped records
  included. Records placed on no contig are not copied. Every `@SQ` is kept.
  Whole contigs are read through a BED of them, 0 to each one's length, so a
  contig whose name holds a colon is read as that name. The same contigs named
  in any order are the same selection. `--samtools` names the samtools to run
  (default: the one on `PATH`).
- The source's index is found by its format: a CRAM's `.crai`; a BAM's
  `.bai` or `.csi`, appended to its name or replacing its suffix. A `.bai`
  beside a CRAM is not its index.
- Before anything is written it refuses: a source, reference, `.fai` or
  regions BED that is missing or empty (`REGION_CRAM_INPUT_MISSING`); a source
  without an index (`REGION_CRAM_SOURCE_INDEX_MISSING`); an output that is the
  source, by its path or a symlink (`REGION_CRAM_OUTPUT_OVERWRITES_SOURCE`); a
  source whose header samtools cannot read (`REGION_CRAM_HEADER_UNREADABLE`);
  a source `@SQ` the reference's `.fai` lacks or gives another length
  (`REGION_CRAM_REFERENCE_MISMATCH`); a selected contig not in both the
  reference and the header (`REGION_CRAM_CONTIG_UNKNOWN`); a selection of both
  or neither, or a contig named twice (`REGION_CRAM_SELECTION_INVALID`); a BED
  with no region or a malformed one (`STRATIFICATION_BED_EMPTY`,
  `STRATIFICATION_BED_*`); an output that is not `.cram`
  (`REGION_CRAM_OUTPUT_FORMAT_INVALID`); threads that are not a whole number
  of at least one (`RESOURCE_THREADS_INVALID`), or a `--memory-gb` that is not
  a finite number above zero (`RESOURCE_MEMORY_INVALID`); with `--sample-id`,
  read groups that are missing or name another sample (`READ_GROUP_*`,
  `SAMPLE_ID_MISMATCH`, `ALIGNMENT_MULTIPLE_SAMPLES`); a samtools that cannot
  start (`REGION_CRAM_TOOL_UNAVAILABLE`) or names no version
  (`REGION_CRAM_TOOL_FAILED`); an output directory that cannot be made
  (`REGION_CRAM_OUTPUT_UNWRITABLE`); an output another pass is writing
  (`REGION_CRAM_OUTPUT_BUSY`); and an output that exists and was made from
  another source, reference or selection, or is not the size its record says
  (`REGION_CRAM_OUTPUT_MISMATCH`), or has no record, or one of another schema
  (`REGION_CRAM_OUTPUT_FOREIGN`), unless `--force`. One made by the same plan,
  the size its record says, is reused (`REUSED`).
- The copy is checked before it is published: the pass itself
  (`REGION_CRAM_COPY_FAILED` when any of its three processes fails); its
  header (`REGION_CRAM_OUTPUT_HEADER_INVALID`); its coordinate order, read back
  decoding only each record's contig and position, since a CRAM index does
  not check order within a contig (`REGION_CRAM_INPUT_UNSORTED`); for whole
  contigs from a BAM, its record count per contig against the BAM's index
  (`samtools idxstats`: `REGION_CRAM_SOURCE_INDEX_UNREADABLE`,
  `REGION_CRAM_RECORD_COUNT_MISMATCH`; a `.crai` counts nothing, so a copy
  from a CRAM is not compared); and `samtools quickcheck`
  (`REGION_CRAM_OUTPUT_INVALID`, as is a read-back that fails). It is written
  under hidden `.partial` names, flushed to disk and renamed into place,
  alignment last (`REGION_CRAM_OUTPUT_UNWRITABLE` if that fails); a failure or
  a signal leaves nothing but the output's lock file (SIGTERM exits 143).
- Beside it, `<name>.region_cram.json` (`region-cram-v1`) records the source
  and reference by path and identity (size and modification time, the source
  index's sha256, the sha256 of the source header's bytes, the `.fai`'s
  sha256), the selection, the selected contigs' `M5`, the read groups, the
  record counts (per contig, and the source index's), samtools' and htslib's
  versions, the threads, the commands, and the output's size, sha256 and
  index sha256.
- It reserves a caller slot for its decode plus encode threads and
  `--memory-gb` (default 2) unless `--no-slot`. The pass runs three processes
  at once -- the decoder, `samtools reheader` (a byte copy) and the encoder --
  and the reservation counts their two thread pools, not their main threads.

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
