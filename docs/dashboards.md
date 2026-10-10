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
host network, with the study mounted at `/workspace` and this toolkit beside
it. Run it from the study root:

```bash
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/run_trio_dashboards.sh
```

| Launcher | Notebook | Container | Port (variable) | Reads |
| --- | --- | --- | --- | --- |
| `run_trio_dashboards.sh` | `trio_dashboard.py` | `giab-marimo-trio` | 2718 (`GIAB_TRIO_DASHBOARD_PORT`) | `<trio root>/tables/`: `accuracy_with_baseline.tsv` or `accuracy.tsv`, `quality.tsv`, the QUAL and GQ tables, `false_negative_snps.tsv` |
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
  `config/machine.local.yaml` (`/workspace/config/...`). `SNP_PIPELINE_CONFIG`
  names a host path and is not passed on.
- The dashboard containers mount the study and the toolkit only, not the
  machine configuration's `data_mounts`: a results root outside the study is
  not visible to them.
- **Each launcher passes on the variables its pages read** that are set, and
  no others: `run_trio_dashboards.sh` `GIAB_TRIO_BENCHMARK_ROOT` and
  `GIAB_SAMPLE_ID` (which fixes the per-sample page to one sample);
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
