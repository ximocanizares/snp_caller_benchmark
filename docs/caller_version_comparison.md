# Comparing two versions of a caller

Re-running a benchmark after a caller is rewritten leaves two sets of numbers
that look alike and are not: same caller name, same metrics, different binary.
The comparison merges them into one table in which every row says which
version produced it.

## Before the re-run: archive a baseline

Copy the results the old binary produced, before the new one overwrites them,
to an archive inside the study (the reference study keeps them under
`baselines/<caller>_<commit>_<date>/`), keeping each run bundle at its path
relative to the results root and the accuracy table at its path relative to
the study:

```text
baselines/<archive>/
  runs/results/<run directory>/<caller>/<sample>/...      the run bundles
  tables/results/trio_benchmark/tables/accuracy.tsv        with its .metadata.json
```

Record which binary produced them (every bundle's `run_metadata.json`
`caller_version`) and checksums of the copy. Then re-run the caller and the
coverage benchmark ([giab_coverage_benchmark.md](giab_coverage_benchmark.md)).

## Build the comparison

From the study root:

```bash
uv run python ../snp_caller_benchmark/scripts/build_caller_version_comparison.py \
  --current-accuracy results/trio_benchmark/tables/accuracy.tsv \
  --current-results results \
  --baseline-accuracy baselines/<archive>/tables/results/trio_benchmark/tables/accuracy.tsv \
  --baseline-results baselines/<archive>/runs/results \
  --output results/trio_benchmark/tables/caller_version_comparison.tsv \
  --accuracy-output results/trio_benchmark/tables/accuracy_with_baseline.tsv
```

- Only the re-run caller contributes baseline rows: the callers that were not
  re-run are the same binary in both tables, and copying them would assert a
  difference that does not exist.
- Each row is traced to its run bundle, through the results layout the
  current accuracy table records; a baseline table that records another layout
  is refused.
- `--output` (`giab-caller-version-comparison-v1`, with a `.metadata.json`
  naming both inputs and each bundle's `caller_version`) is what the caller
  version dashboard reads.
- `--accuracy-output` writes an accuracy-schema table that carries the
  previous binary as a caller series of its own. The per-sample trio
  dashboard and the trio summary tables read `accuracy_with_baseline.tsv` in
  place of `accuracy.tsv` when it exists: rebuild the trio summary
  ([trio_summary.md](trio_summary.md)) after it.

The dashboard is `run_caller_version_dashboard.sh`
([dashboards.md](dashboards.md)).
