#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# Runs where it is called from -- a study's root. The pages read the machine
# configuration and their tables relative to the working directory, and a
# relative output directory is the caller's. This script used to `cd` here
# first, so since the repositories split it rendered the toolkit's (absent)
# results into the toolkit's tree, and it exported one study's three samples
# whatever the study.
#
# The notebooks and the snp_pipeline they import are all this toolkit's, so a
# script run from another checkout or worktree does not pair this tree's pages
# with the main checkout's modules. Same reasoning as container.sh's own_python.
export PYTHONPATH="${project_root}/src${PYTHONPATH:+:${PYTHONPATH}}"

usage() {
  cat <<'EOF'
Usage: export_trio_dashboards.sh (--sample ID ... | --dataset NAME) [OUTPUT_DIR]

Render the per-sample trio page once per sample (<OUTPUT_DIR>/<ID>.html), the
trio summary page (trio_summary.html) and the repeatability page
(repeatability.html) to static HTML, from the study root.

  --sample ID      A sample to export; repeatable.
  --dataset NAME   Export every sample the machine configuration declares
                   under datasets.NAME.samples.
  -h, --help       Show this help.

OUTPUT_DIR defaults to <roots.results>/trio_benchmark/exports, the results
root being the machine configuration's. GIAB_TRIO_BENCHMARK_ROOT and
GIAB_REPEATABILITY_ROOT move the tables the pages read.
EOF
}

samples=()
dataset=""
output_dir=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --sample)
      [[ $# -ge 2 ]] || { echo "--sample needs a sample id." >&2; exit 2; }
      samples+=("$2")
      shift 2
      ;;
    --dataset)
      [[ $# -ge 2 ]] || { echo "--dataset needs a dataset name." >&2; exit 2; }
      dataset="$2"
      shift 2
      ;;
    -h | --help)
      usage
      exit 0
      ;;
    -*)
      echo "Unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
    *)
      [[ -z "$output_dir" ]] || { echo "Only one output directory." >&2; exit 2; }
      output_dir="$1"
      shift
      ;;
  esac
done

if [[ -n "$dataset" && ${#samples[@]} -gt 0 ]]; then
  echo "Give --sample or --dataset, not both." >&2
  exit 2
fi
if [[ -n "$dataset" ]]; then
  # A plain assignment, so a configuration that is missing or lacks the
  # dataset stops the script with the configuration's own error.
  dataset_samples="$(uv run --frozen python -c '
import sys
from snp_pipeline.errors import PipelineError
from snp_pipeline.project_config import current
try:
    dataset = current().dataset(sys.argv[1])
except PipelineError as error:
    print(f"ERROR [{error.code}] {error}", file=sys.stderr)
    raise SystemExit(error.exit_code)
print("\n".join(dataset.samples))
' "$dataset")"
  if [[ -n "$dataset_samples" ]]; then
    mapfile -t samples <<<"$dataset_samples"
  fi
fi
if [[ ${#samples[@]} -eq 0 ]]; then
  echo "No sample to export: give --sample ID, or --dataset NAME with samples." >&2
  usage >&2
  exit 2
fi

if [[ -z "$output_dir" ]]; then
  output_dir="$(uv run --frozen python -m snp_pipeline.reporting.dashboard_roots \
    trio_benchmark exports)"
fi
mkdir -p "$output_dir"

for sample_id in "${samples[@]}"; do
  GIAB_SAMPLE_ID="$sample_id" uv run --frozen marimo export html \
    --no-include-code \
    --force \
    --output "${output_dir}/${sample_id}.html" \
    "${project_root}/marimo/trio_dashboard.py"
done

uv run --frozen marimo export html \
  --no-include-code \
  --force \
  --output "${output_dir}/trio_summary.html" \
  "${project_root}/marimo/trio_summary_dashboard.py"

uv run --frozen marimo export html \
  --no-include-code \
  --force \
  --output "${output_dir}/repeatability.html" \
  "${project_root}/marimo/repeatability_dashboard.py"

echo "Dashboard HTML files written to: ${output_dir}"
