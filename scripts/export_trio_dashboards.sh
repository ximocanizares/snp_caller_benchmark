#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
output_dir="${1:-results/trio_benchmark/exports}"

if [[ "$output_dir" != /* ]]; then
  output_dir="${project_root}/${output_dir}"
fi

mkdir -p "$output_dir"
cd "$project_root"

for sample_id in HG002 HG003 HG004; do
  GIAB_SAMPLE_ID="$sample_id" uv run --frozen marimo export html \
    --no-include-code \
    --force \
    --output "${output_dir}/${sample_id}.html" \
    marimo/trio_dashboard.py
done

uv run --frozen marimo export html \
  --no-include-code \
  --force \
  --output "${output_dir}/trio_summary.html" \
  marimo/trio_summary_dashboard.py

uv run --frozen marimo export html \
  --no-include-code \
  --force \
  --output "${output_dir}/repeatability.html" \
  marimo/repeatability_dashboard.py

echo "Dashboard HTML files written to: ${output_dir}"
