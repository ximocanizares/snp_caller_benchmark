# Dashboards

The Marimo dashboards in `marimo/` are read-only: they read a study's
precomputed canonical tables and open no VCF or BAM. When a table is missing,
a page says which file, and which command writes it.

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
| `run_trio_dashboards.sh` | `trio_dashboard.py` | `giab-marimo-trio` | 2718 (`GIAB_TRIO_DASHBOARD_PORT`) | `<results>/trio_benchmark/tables/`: `accuracy_with_baseline.tsv` or `accuracy.tsv`, `quality.tsv`, the QUAL and GQ tables; and `results/trio_benchmark/tables/false_negative_snps.tsv`, always study-relative |
| | `trio_summary_dashboard.py` | `giab-marimo-summary` | 2719 (`GIAB_TRIO_SUMMARY_PORT`) | the `trio_summary_*.tsv` tables ([trio_summary.md](trio_summary.md)) |
| `run_mendelian_dashboard.sh` | `mendelian_dashboard.py` | `giab-marimo-mendelian` | 2720 (`SNP_PIPELINE_MENDELIAN_DASHBOARD_PORT`) | `<results>/trio_benchmark/tables/mendelian.tsv` and `mendelian_parts/` ([mendelian.md](mendelian.md)) |
| `run_repeatability_dashboard.sh` | `repeatability_dashboard.py` | `giab-marimo-repeatability` | 2721 (`SNP_PIPELINE_REPEATABILITY_DASHBOARD_PORT`) | `results/repeatability/*/tables/` ([repeatability.md](repeatability.md)) |
| `run_population_dashboard.sh` | `population_dashboard.py` | `giab-marimo-ibs` | 2722 (`SNP_PIPELINE_POPULATION_DASHBOARD_PORT`) | `results/ibs_population_benchmark/` ([population.md](population.md)) |
| `run_caller_version_dashboard.sh` | `caller_version_dashboard.py` | `giab-marimo-caller-version` | 2723 (`SNP_PIPELINE_CALLER_VERSION_DASHBOARD_PORT`) | `<results>/trio_benchmark/tables/caller_version_comparison.tsv` ([caller_version_comparison.md](caller_version_comparison.md)) |

`<results>` is the machine configuration's results root; `results/...` is
relative to the study, whatever the results root.

- **Without `SNP_PIPELINE_WORKSPACE_ROOT` a launcher mounts the toolkit**,
  which holds no results.
- `SNP_PIPELINE_IMAGE` selects the image, `GIAB_DASHBOARD_HOST` the host the
  launcher advertises (default: the machine's first address); each port has
  its own variable, and the Mendelian, repeatability, population and
  caller-version containers' names have one too, all named at the top of each
  script.
- A launcher replaces its own containers and no others.
- The dashboard containers mount the study and the toolkit only, not the
  machine configuration's `data_mounts`: a results root outside the study is
  not visible to them.
- `run_population_dashboard.sh` passes on every `IBS_DASHBOARD_*` variable
  that is set: `IBS_DASHBOARD_ROOT`, relative to the study, shows another
  results tree (an archived one, say); `IBS_DASHBOARD_TABLES_ROOT` another
  tables directory; `IBS_DASHBOARD_DISTANCE_UNIVERSE` (`union` or
  `reference`) the population-structure universe; and the scale bounds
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

## Serving a page without a launcher

The study's environment has marimo, so any page can also be served from the
study root on the host. This is how to serve the SSR page, which has no
launcher, or a page with an environment variable a launcher does not pass on
(`GIAB_REPEATABILITY_ROOT` for the repeatability page):

```bash
SSR_DASHBOARD_ROOT=results/ssr_benchmark \
  uv run marimo run --host 0.0.0.0 --port 2724 --headless --no-token \
  ../snp_caller_benchmark/marimo/ssr_dashboard.py
```

The SSR page reads `<SSR_DASHBOARD_ROOT>/tables/` (default
`results/ssr_benchmark`, the SSR run config's `outputs.directory`), and
refuses a genotype table above `SSR_DASHBOARD_MAX_GENOTYPE_ROWS` rows (default
500,000).

### Contig compatibility

Before a caller run, check that a manifest's reference index, alignment
header, BED and truth VCF agree on contig names and lengths. The page lists
the study's `config/manifests/*.yaml` and inspects headers and indexes only:

```bash
uv run marimo run --headless ../snp_caller_benchmark/marimo/contig_compatibility_dashboard.py
```

## Static HTML exports

`marimo export html` renders a page to one HTML file without serving it. From
the study root (on the host or in the container):

```bash
uv run marimo export html --no-include-code --force \
  --output results/trio_benchmark/trio_dashboard.html \
  ../snp_caller_benchmark/marimo/trio_dashboard.py
```

The per-sample page takes its sample from `GIAB_SAMPLE_ID`; one file per
sample, plus the summary and repeatability pages:

```bash
for sample in HG002 HG003 HG004; do
  GIAB_SAMPLE_ID="$sample" uv run marimo export html --no-include-code --force \
    --output "results/trio_benchmark/exports/$sample.html" \
    ../snp_caller_benchmark/marimo/trio_dashboard.py
done
uv run marimo export html --no-include-code --force \
  --output results/trio_benchmark/exports/trio_summary.html \
  ../snp_caller_benchmark/marimo/trio_summary_dashboard.py
uv run marimo export html --no-include-code --force \
  --output results/trio_benchmark/exports/repeatability.html \
  ../snp_caller_benchmark/marimo/repeatability_dashboard.py
```

The contig compatibility page exports the same way. The toolkit's
`export_dashboard.sh`, `export_trio_dashboards.sh` and
`export_contig_dashboard.sh` run these commands, but change into the toolkit's
directory first, so they read and write the toolkit's `results/`, not the
study's (and the trio one fixes the samples to HG002-HG004): use the commands
above from the study root.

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
