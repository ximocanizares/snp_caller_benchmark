# Dashboards

The Marimo dashboards in `marimo/` are read-only: they read a study's
precomputed canonical tables and open no VCF or BAM. When a table is missing,
a page says which file, and which command writes it.

## Where each page reads

Every page takes its root the same way: its own variable when set, relative
to the working directory (the study); otherwise its directory under the
machine configuration's results root (`roots.results`, written `<results>`
below).

| Variable | Default | Pages |
| --- | --- | --- |
| `GIAB_TRIO_BENCHMARK_ROOT` | `<results>/trio_benchmark` | per-sample trio, trio summary, Mendelian, caller version: all read `<root>/tables/` |
| `GIAB_REPEATABILITY_ROOT` | `<results>/repeatability` | repeatability: `<root>/*/tables/` |
| `IBS_DASHBOARD_ROOT` | `<results>/ibs_population_benchmark` | population |
| `SSR_DASHBOARD_ROOT` | `<results>/ssr_benchmark` | SSR: `<root>/tables/` |

The variable moves the tables a page reads, not the runs: the per-sample trio
page's runtime and Ti/Tv panels and the trio summary's runtime panel find
their runs under `<results>`, through the results layout `accuracy.tsv`
records. The contig compatibility page reads no results; it lists the study's
`config/manifests/*.yaml`.

## Launchers

Each launcher serves its pages with `marimo run` (no token, no source sent to
the browser) from the development image, in a container of its own on the
host network, with the study mounted at `/workspace`, this toolkit beside
it, and, read-only, what the pages read outside them (below). Run it from
the study root:

```bash
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/run_trio_dashboards.sh
```

| Launcher | Notebook | Container | Port (variable) | Reads |
| --- | --- | --- | --- | --- |
| `run_trio_dashboards.sh` | `trio_dashboard.py` | `giab-marimo-trio` | 2718 (`GIAB_TRIO_DASHBOARD_PORT`) | `<trio root>/tables/`: `accuracy_with_baseline.tsv` or `accuracy.tsv`, `quality.tsv`, the QUAL and GQ tables, `false_negative_snps.tsv`, `accuracy_by_stratum.tsv`, `run_resources.tsv` |
| | `trio_summary_dashboard.py` | `giab-marimo-summary` | 2719 (`GIAB_TRIO_SUMMARY_PORT`) | the `trio_summary_*.tsv` tables ([trio_summary.md](trio_summary.md)) |
| `run_mendelian_dashboard.sh` | `mendelian_dashboard.py` | `giab-marimo-mendelian` | 2720 (`SNP_PIPELINE_MENDELIAN_DASHBOARD_PORT`) | `<trio root>/tables/mendelian.tsv` and `mendelian_parts/` ([mendelian.md](mendelian.md)) |
| `run_repeatability_dashboard.sh` | `repeatability_dashboard.py` | `giab-marimo-repeatability` | 2721 (`SNP_PIPELINE_REPEATABILITY_DASHBOARD_PORT`) | `<repeatability root>/*/tables/` ([repeatability.md](repeatability.md)) |
| `run_population_dashboard.sh` | `population_dashboard.py` | `giab-marimo-ibs` | 2722 (`SNP_PIPELINE_POPULATION_DASHBOARD_PORT`) | `<population root>` ([population.md](population.md)) |
| `run_caller_version_dashboard.sh` | `caller_version_dashboard.py` | `giab-marimo-caller-version` | 2723 (`SNP_PIPELINE_CALLER_VERSION_DASHBOARD_PORT`) | `<trio root>/tables/caller_version_comparison.tsv` ([caller_version_comparison.md](caller_version_comparison.md)) |
| `run_ssr_dashboard.sh` | `ssr_dashboard.py` | `giab-marimo-ssr` | 2724 (`SNP_PIPELINE_SSR_DASHBOARD_PORT`) | `<SSR root>/tables/` ([ssr_hipstr.md](ssr_hipstr.md)) |
| `run_contig_dashboard.sh` | `contig_compatibility_dashboard.py` | `giab-marimo-contig` | 2725 (`SNP_PIPELINE_CONTIG_DASHBOARD_PORT`) | the study's `config/manifests/*.yaml` and the headers and indexes they name ([below](#contig-compatibility)) |

- **The trio page reads `quality.tsv` whole.** A tables directory that keeps
  the quality table as Parquet (`outputs.quality_storage: parquet`) has none;
  the page says so on its `quality.tsv` note (`QUALITY_TABLE_IN_PARQUET`) and
  draws its other panels. To see the QUAL panels, export a few runs to
  `<tables>/quality.tsv` --
  `uv run python -m snp_pipeline.benchmark.quality_parquet export --tables-dir <tables> --sample <sample> [--caller <caller>] --output <tables>/quality.tsv`
  -- keeping in mind it is about 110 bytes a call, and a whole-genome run is
  millions of calls. The page names the runs an export of some runs holds,
  and does not read an export the dataset was published again since
  (`QUALITY_EXPORT_STALE`)
  ([giab_coverage_benchmark.md](giab_coverage_benchmark.md#keeping-the-quality-table-as-parquet)).
- **Without `SNP_PIPELINE_WORKSPACE_ROOT` a launcher mounts the toolkit**,
  which holds no results.
- `SNP_PIPELINE_IMAGE` selects the image, `GIAB_DASHBOARD_HOST` the host the
  launcher advertises (default: the machine's first address); each port has
  its own variable, and every container but the two trio ones has a name
  variable too (`SNP_PIPELINE_<PAGE>_DASHBOARD_CONTAINER`), all named at the
  top of each script.
- A launcher replaces its own containers and no others.
- In a container the pages read the study's own
  `config/machine.local.yaml` (`/workspace/config/...`), or the study's file
  `SNP_PIPELINE_DASHBOARD_CONFIG` names -- relative to the study, or an
  absolute path inside it -- which the launcher hands to every container as
  `SNP_PIPELINE_CONFIG=/workspace/<path>` and reads itself for what to mount
  ([below](#comparing-callers-from-a-second-machine-configuration)). A file
  outside the study is refused, since no container could read it.
  `SNP_PIPELINE_CONFIG` itself names a host path and is not passed on.
- **The dashboard containers also mount what their pages read, and only
  that.** Besides the study and the toolkit, a launcher mounts, read-only,
  the real path of the machine configuration's results root, and of the
  directory the page's own root variable names when it is set
  (`GIAB_TRIO_BENCHMARK_ROOT`, `GIAB_REPEATABILITY_ROOT`, `IBS_DASHBOARD_ROOT`
  and `IBS_DASHBOARD_TABLES_ROOT`, `SSR_DASHBOARD_ROOT`; relative to the
  study). The contig page reads no results: its launcher mounts the source
  and data roots instead, where its manifests' inputs are. Each is mounted at
  that same real path, so a link from the study's `results/` into a data disk
  resolves inside the container -- and only that directory is: not the disk,
  nor a data root around it, which may hold other projects' files. One inside
  the study or the toolkit, or inside another one mounted, is not mounted
  again. The listing is
  `python -m snp_pipeline.project_config --page-mounts`, run with the study's
  interpreter (`<study>/.venv/bin/python`; `SNP_PIPELINE_HOST_PYTHON`
  overrides it, a relative one from where the launcher is started). A
  directory that does not exist is not mounted: the launcher's `Data:` line
  names it and the pages start, saying what they miss. One whose real path
  would cover or lie inside `/workspace` or the toolkit's mount
  (`PAGE_MOUNT_REFUSED`), or no interpreter to read the configuration, stops
  the launcher before any container is replaced. A study without the
  configuration file mounts no data, and the `Data:` line says so.
- **Each launcher passes on the variables its pages read** that are set, and
  no others: `run_trio_dashboards.sh` `GIAB_TRIO_BENCHMARK_ROOT`,
  `GIAB_SAMPLE_ID` (which fixes the per-sample page to one sample) and
  `GIAB_REFERENCE_CALLER` (the caller the per-sample page's reference
  selector starts on, when the tables have it);
  `run_mendelian_dashboard.sh` and `run_caller_version_dashboard.sh`
  `GIAB_TRIO_BENCHMARK_ROOT`; `run_repeatability_dashboard.sh`
  `GIAB_REPEATABILITY_ROOT`; `run_ssr_dashboard.sh` every `SSR_DASHBOARD_*`
  (the root, and `SSR_DASHBOARD_MAX_GENOTYPE_ROWS`, the genotype table's
  bound, default 500,000 rows); `run_contig_dashboard.sh` every
  `CONTIG_DASHBOARD_*` (`CONTIG_DASHBOARD_MANIFEST`, below); and
  `run_population_dashboard.sh` every `IBS_DASHBOARD_*`:
  `IBS_DASHBOARD_ROOT` shows another results tree (an archived one, say);
  `IBS_DASHBOARD_TABLES_ROOT` another tables directory;
  `IBS_DASHBOARD_DISTANCE_UNIVERSE` (`union` or `reference`) the
  population-structure universe; and the scale bounds
  (`IBS_DASHBOARD_AF_SCATTER_MAX_ROWS`,
  `IBS_DASHBOARD_DISTANCE_CORRELATION_MAX_ROWS`,
  `IBS_DASHBOARD_AUDIT_COUNT_MAX_BYTES` and the rest the page lists) reach
  the page the same way:

  ```bash
  SNP_PIPELINE_WORKSPACE_ROOT="$PWD" \
  IBS_DASHBOARD_ROOT=<archived results>/ibs_population_benchmark \
    ../snp_caller_benchmark/scripts/run_population_dashboard.sh
  ```

The per-sample trio page switches between the samples `accuracy.tsv` holds;
its "Coverage robustness" panel is the downsampled matrix of
[giab_coverage_benchmark.md](giab_coverage_benchmark.md).

### Comparing callers from a second machine configuration

A second machine configuration lets a study keep a second set of results --
a comparison of callers, say -- beside the first without touching it. It is
a copy of `config/machine.local.yaml` that differs in `roots.results`
(relative to the study, say `results/<sub>/<comparison>`, where
`results/<sub>` may link into a data disk).

1. Run the comparison under it:

   ```bash
   SNP_PIPELINE_CONFIG=config/machine.<second>.local.yaml \
     uv run python ../snp_caller_benchmark/scripts/run_coverage_benchmarks.py \
       --config config/<comparison>.yaml
   ```

   `--machine-config config/machine.<second>.local.yaml` does the same; given
   both, `--machine-config` wins. The tables land in
   `<roots.results of that configuration>/<outputs.tables_directory>`. The
   trio pages read `<results>/trio_benchmark/tables`, so the comparison's run
   config sets `outputs.tables_directory: trio_benchmark/tables`.

2. Serve them, from the study root:

   ```bash
   SNP_PIPELINE_WORKSPACE_ROOT="$PWD" \
   SNP_PIPELINE_DASHBOARD_CONFIG=config/machine.<second>.local.yaml \
     ../snp_caller_benchmark/scripts/run_trio_dashboards.sh
   ```

   Every container gets
   `SNP_PIPELINE_CONFIG=/workspace/config/machine.<second>.local.yaml`, so
   the pages read that configuration's `<results>/trio_benchmark/tables`. The
   containers mount the study at `/workspace`, the toolkit beside it, and the
   real path of that results root, read-only at the same path --
   `/<disk>/<sub>/<comparison>` when `results/<sub>` links to `/<disk>/<sub>`
   -- and nothing else of the disk; the `Data:` line names what was mounted.
   For tables elsewhere, add `GIAB_TRIO_BENCHMARK_ROOT=<directory>` (relative
   to the study), whose real path is mounted too. The trio containers' names
   are fixed, so this replaces the pages of the study's own configuration;
   run the launcher again without `SNP_PIPELINE_DASHBOARD_CONFIG` to go back.

### Per-stratum accuracy and run resources

Two sections of the per-sample trio page compare callers by coverage from
tables the coverage benchmark writes beside `accuracy.tsv`
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#happy-and-the-tables));
each says which file is missing or unreadable, and what writes it, rather
than failing. They answer: in which strata, for which variant type and at
which coverage does a caller lose against the others, by how much, and at
what cost.

Above both, a **Reference caller** selector (none by default;
`GIAB_REFERENCE_CALLER` names the caller it starts on) and, for the
per-stratum sections, a **Samples** selector: the page's sample, any other
sample of the table, or **trio (pooled counts)**, which sums TP, FP and FN
over every sample per caller, coverage and replicate, for the strata every
sample has (a sample's own strata are shown per sample only, and the page
says how many it left out).

**Per-stratum accuracy** reads `accuracy_by_stratum.tsv` (hap.py's accuracy in
each stratum of the run config's stratification set). It is its own section,
not the "Region strata" heatmap above it, which groups `accuracy.tsv` on its
run label (`region_stratum`). Selectors: variant type (**SNP + INDEL**, the
default where the table has both, draws the two side by side in one strata
order, ranked by the type chosen under "Ranked by"), filter, coverage (the
lowest by default: there the callers differ most) and metric (F1, recall,
precision, genotype concordance). A set holds dozens of strata, so they are:

- **ranked** by the lowest value any caller has in the stratum (worst caller
  first), by the largest difference between two callers, by the reference's
  deficit (its value minus the best other caller's, most negative first), in
  the stratification set's order (the pins' order), or by name;
- **found** by text in their id (ignoring case) and by **family**: the first
  directory of the stratum's file in its index, qualified by the `group:`
  label the set's selector gave it, if any (`Repeats / homopolymers`) -- both
  read from the table's sidecar (`stratum_index`); a table written before the
  sidecar recorded them falls back to the id's leading letters (`gc` for
  `gc20to25_slop50`);
- **filtered** by the variants the metric rests on (TP + FP for precision,
  TP + FN for recall, TP + FP + FN for F1, TP for genotype concordance), and
  by **Hide complements**, on by default: a stratum holding more than 50% of
  the evaluated region's truth variants (`accuracy.tsv`'s whole-region TP +
  FN of the same runs) -- the complement of a small stratum, which says
  little the whole region does not -- is left out, and counted;
- **paged**: 40 strata per page by default, so a figure stays readable;
- **counted**: every stratum is named with its truth variants, marked `*`
  when the metric rests on fewer than 100 variants; each cell says its value
  with the counts it rests on (`0.912 (412/451)` for precision and recall,
  `0.912 (n=451)` otherwise); a cell whose Wilson 95% interval is wider than
  0.1 (a number input; for F1 the wider of its precision's and recall's, for
  genotype concordance its recall's) is greyed and hatched. The folded
  "Stratum ranking" table carries each caller's value, denominator, interval
  and, with a reference, `delta_vs_best_other` and `delta_<caller>` (both
  types' columns, prefixed `snp_` and `indel_`, in SNP + INDEL mode); "Stratum
  counts" carries TP, FP, FN, both intervals, the stratum's bases and its
  bases inside the confident BED.

The colour is the error rate, 1 - metric, on a log scale from a power of ten
at or below the smallest error drawn (never below 1e-4) to 1, so 0.99 and
0.985 are as far apart as 0.90 and 0.85; the cell text gives the value
itself. A metric is undefined -- a blank cell, ranked last -- only without a
denominator: precision without a call, recall without a truth variant, F1
without either (`AccuracyRecord.metric_or_none`). A caller that calls nothing
where there are truth variants has recall 0 and F1 0; one whose every call is
false, precision 0 and F1 0. A caller's value is the mean over its replicates
that define the metric.

With a reference caller, a second figure shows the matching strata (rows)
by coverage (columns): each cell the reference's value minus the best other
caller's, on a diverging scale centred at 0 (red where it loses), strata
ranked by their worst deficit over the coverages. Below, one stratum
(searchable) is drawn by coverage: recall, precision, F1 and genotype
concordance, one line per caller, with its counts by coverage. The figures
download as SVG, TSV and metadata like the rest of the page.

**Run resources by coverage**, under "Runtime and memory", reads
`run_resources.tsv`: CPU-hours first (wall time times the mean CPU use a run
recorded; none, never inferred from the threads, without it), then
wall-clock hours and peak RSS by coverage, one line per caller labelled with
its threads, the mean over replicates with their SD; then each caller's
completed stages (pop_var_caller's `generate-psps`, `estimate-parameters`,
`call-from-psps`, or a hand record's), stacked by coverage. One box above the
figure lists everything that keeps the runs from comparing: more than one
host, or hosts not recorded (`unknown`: runs recorded before
`run_metadata.json` had `host`, or by hand without one); differing threads;
threads not recorded; runs measured both by the managed runner and by hand;
runs without a record; runs without CPU use; and concurrent jobs. A second
box lists the distinct notes the records carry, per caller; runs without a
recorded wall time are named and left out of the means. With a reference
caller, a folded table gives each caller's CPU-hours and wall hours as a
ratio to the reference's, per coverage.

The older "Runtime and memory" panel above it reads the selected run's own
`run_metadata.json` files (`reporting.performance.load_runtime_rows`, which
takes a number by the same rules as `run_resources.tsv`); an unreadable
record is named there (`RUN_METADATA_UNREADABLE`) instead of failing the page.

### Derived callers and alleles written more than once

A run config's derived callers -- pseudo-callers that keep one record of each
allele a caller's VCF writes more than once
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#derived-callers)) --
are shown beside their base caller on both trio pages, by one filter
(`reporting.duplicate_allele_tables.report_callers_with_derived`): a derived
caller recorded in `accuracy.tsv`'s sidecar (`derived_callers`) is shown when
its base is a caller the page reports, after the callers, grouped by base.
The per-sample page applies it to its known callers; the trio summary builder
(`build_trio_summary_tables.py`) to its own callers, recording the list and
each derived caller's base in the summary tables' sidecars, and the summary
page draws the callers recorded there. A derived caller is labelled `<base
label> (<name>)` and drawn in a shade of its base's colour, distinct for each
derived caller of one base and the same on every page
(`DerivedCallerStyle`). They have no run resources (a derived caller ran
nothing), and no column of the caller-overlap table.

The per-sample page's last section, **Alleles written more than once**,
reads the coverage benchmark's duplicate-allele report
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#alleles-written-more-than-once)):
`duplicate_allele_summary.tsv` and the sites table in the storage the
summary's sidecar records (`duplicate_allele_sites.parquet` or `.tsv`; the
Parquet one first when the sidecar says none). For the page's sample it
shows the callers that write an allele more than once; the summary by caller,
coverage and record class (each run's `ALL` row, and a row per class); and
every record -- its class, FILTER, QUAL, GT, GQ, DP, dosage, the truth's
genotype, whether it is in the confident region, whether it carries the
truth's number of copies of the ALT, and the truth variants near it.
Selectors narrow both tables by caller, coverage (in coverage and seed order)
and record class, and the records to the alleles whose records disagree in
genotype or that lie in the confident region; each table is searchable and
sortable, and downloads as TSV. Without the report, the section says which
files it needs and what writes them.

### Contig compatibility

Before a caller run, check that a manifest's reference index, alignment
header, BED and truth VCF agree on contig names and lengths. The page lists
the study's `config/manifests/*.yaml`, opens the first in name order (or the
one `CONTIG_DASHBOARD_MANIFEST` names, as listed:
`config/manifests/<name>.yaml`), and inspects headers and indexes only:

```bash
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" \
CONTIG_DASHBOARD_MANIFEST=config/manifests/<manifest>.yaml \
  ../snp_caller_benchmark/scripts/run_contig_dashboard.sh
```

## Serving a page without a launcher

The study's environment has marimo, so any page can also be served from the
study root on the host, with the same variables:

```bash
SSR_DASHBOARD_ROOT=<results>/ssr_benchmark \
  uv run marimo run --host 0.0.0.0 --port 2724 --headless --no-token \
  ../snp_caller_benchmark/marimo/ssr_dashboard.py
```

## Static HTML exports

`marimo export html` renders a page to one HTML file without serving it. The
export scripts run it from where they are called -- the study root, on the
host or in the container -- with the pages and modules of the toolkit they sit
in, and read the same variables as the pages. A relative output path is the
caller's; the defaults are under `<results>`:

```bash
../snp_caller_benchmark/scripts/export_dashboard.sh
../snp_caller_benchmark/scripts/export_trio_dashboards.sh --dataset <dataset>
../snp_caller_benchmark/scripts/export_contig_dashboard.sh
```

| Script | Writes | Default |
| --- | --- | --- |
| `export_dashboard.sh [OUTPUT_HTML]` | the per-sample trio page (`GIAB_SAMPLE_ID` fixes the sample) | `<results>/trio_benchmark/trio_dashboard.html` |
| `export_trio_dashboards.sh (--sample ID ... \| --dataset NAME) [OUTPUT_DIR]` | one per-sample page per sample (`<ID>.html`), `trio_summary.html` and `repeatability.html` | `<results>/trio_benchmark/exports` |
| `export_contig_dashboard.sh [OUTPUT_HTML]` | the contig compatibility page | `<results>/contig_compatibility_dashboard.html` |

`export_trio_dashboards.sh` takes its samples from `--sample` (repeatable), or
every sample `datasets.<NAME>.samples` declares in the machine configuration
with `--dataset`; it refuses neither or both. The same exports by hand:

```bash
for sample in <sample> <sample>; do
  GIAB_SAMPLE_ID="$sample" uv run marimo export html --no-include-code --force \
    --output "<results>/trio_benchmark/exports/$sample.html" \
    ../snp_caller_benchmark/marimo/trio_dashboard.py
done
uv run marimo export html --no-include-code --force \
  --output <results>/trio_benchmark/exports/trio_summary.html \
  ../snp_caller_benchmark/marimo/trio_summary_dashboard.py
```

## Figure bundles and their audit

Each rendered figure can be downloaded as publication-quality SVG together with
the exact plotted TSV rows and JSON metadata (`giab-figure-export-v1`), which
records a hash of the plotted rows so an export can be audited later. The same
metadata carries optional figure-style fields: axis units, metric definitions
and denominators, axis clipping, notes and publication panel labels.

Audit exported SVG/TSV/JSON bundles:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/audit_dashboard_exports.py \
  --export-dir results/trio_benchmark/exports \
  --figures-dir results/trio_benchmark/figures \
  --allow-missing-figures-dir
```

It writes `export_audit.tsv` and `export_audit.json` (`--audit-id` names them
otherwise). Analysis runs only create the dashboards; a final, pre-rendered
publication figure pass is a separate step that fills
`results/trio_benchmark/figures` with audited SVG/TSV/JSON bundles once the
figure set is frozen. For a frozen set, list one expected figure id per line
(blank lines and `#` comments ignored) and pass it, or name ids one by one
with `--expected-figure-id`:

```bash
podman exec snp-pipeline-dev uv run python ../snp_caller_benchmark/scripts/audit_dashboard_exports.py \
  --export-dir results/trio_benchmark/exports \
  --figures-dir results/trio_benchmark/figures \
  --expected-figure-list config/publication_figures.txt
```
