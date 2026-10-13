# Trio summary tables

The joint trio summary dashboard draws precomputed `trio_summary_*.tsv` tables
rather than reducing the canonical tables itself: accuracy and caller-output
trends over coverage, the Pareto of GIAB error against Mendelian violations
and the points missing from it, GQ/DP means, and the TP/FP QUAL box plots.

## Inputs

From the trio benchmark's tables directory, `<results>/trio_benchmark/tables`
(`--tables-dir`), the results root being the machine configuration's
(`roots.results`; `--config` names the machine configuration), except the
Pareto's accuracy table, which is another run's:

| Input | Built by | Option |
| --- | --- | --- |
| `accuracy_with_baseline.tsv` if present, else `accuracy.tsv` | [caller_version_comparison.md](caller_version_comparison.md), [giab_coverage_benchmark.md](giab_coverage_benchmark.md) | `--accuracy` |
| `quality.tsv` | [giab_coverage_benchmark.md](giab_coverage_benchmark.md) | `--quality` |
| `mendelian.tsv` | [mendelian.md](mendelian.md) | `--mendelian` |
| `genotype_quality_summary.tsv` | [giab_coverage_benchmark.md](giab_coverage_benchmark.md) | `--genotype-quality-summary` |
| the hap.py accuracy of the run the Mendelian rows come from | its own coverage benchmark run config | `--pareto-accuracy` |

A tables directory whose run config keeps the quality table as Parquet
(`outputs.quality_storage: parquet`) has no `quality.tsv`, and the build
refuses it (`QUALITY_TABLE_IN_PARQUET`) rather than summarize no rows or load
every run. Export the runs to summarize and name the export with `--quality`:

```bash
uv run python -m snp_pipeline.benchmark.quality_parquet export \
  --tables-dir <tables> --output <export>.tsv            # every run
uv run python ../snp_caller_benchmark/scripts/build_trio_summary_tables.py \
  --quality <export>.tsv
```

An export of some runs only (`--caller`, `--sample`, `--run-id`) is refused
(`QUALITY_EXPORT_PARTIAL`) unless `--allow-partial-quality` says the summary
is of those runs; the summary's sidecars record the export's selection. An
export the dataset was published again since is refused
(`QUALITY_EXPORT_STALE`), with or without the flag, naming the command that
exports it again
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#keeping-the-quality-table-as-parquet)).

The Pareto's GIAB-error axis must be measured over the regions the Mendelian
rows were: the accuracy of the same run, over the same BED. By default it is
`<tables-dir>/../../<run_id>/tables/accuracy.tsv` for the one run id of
`mendelian.tsv` -- `<results>/<run_id>/tables/accuracy.tsv` with the default
`--tables-dir`, but it moves with `--tables-dir` -- which is where a run benchmarked with
`full_coverage.run_id: directory` and `tables_directory: <run_id>/tables` puts
it. A Mendelian table with rows of several runs needs `--pareto-accuracy`.

## Build

From the study root, after any of the inputs changes:

```bash
uv run python ../snp_caller_benchmark/scripts/build_trio_summary_tables.py
```

It writes `trio_summary_accuracy_trend.tsv`,
`trio_summary_caller_output_trend.tsv`, `trio_summary_pareto.tsv`,
`trio_summary_pareto_missing.tsv`, `trio_summary_gq_dp_trend.tsv`,
`trio_summary_qual_boxplot.tsv`, `trio_summary_qual_boxplot_fliers.tsv` and
`trio_summary_qual_boxplot_axes.tsv`, each with a `.metadata.json` sidecar,
into the tables directory (`--output-dir` elsewhere). The dashboard warns when
an input changed after the summary was built, and says how to rebuild it.
Each coverage point is labelled with its own coverage.

Unlike the canonical tables, which take any caller and sample, the joint
summary reports a fixed set of callers, in a fixed order
(`reporting.trio_summary_tables.TRIO_SUMMARY_CALLERS`: freebayes, gatk,
deepvariant, pop_var_caller and pop_var_caller_previous), and leaves the
rows of any other caller out of every table; its page draws those callers.
The one addition is a coverage benchmark's derived callers of those callers
([giab_coverage_benchmark.md](giab_coverage_benchmark.md#derived-callers)),
which the accuracy input's sidecar records (`derived_callers`): they follow
the fixed set, grouped by base, by the filter the per-sample page uses too
([dashboards.md](dashboards.md#derived-callers-and-alleles-written-more-than-once)).
The tables' sidecars record the callers they were built for
(`parameters.callers`) and, only when there are any, each derived caller's
base (`parameters.derived_callers`); the page draws those callers, a derived
one as `<base label> (<name>)` in a shade of its base's colour.
