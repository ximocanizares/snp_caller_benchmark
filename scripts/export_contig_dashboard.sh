#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
output_path="${1:-results/contig_compatibility_dashboard.html}"

if [[ "$output_path" != /* ]]; then
  output_path="${project_root}/${output_path}"
fi

mkdir -p "$(dirname "$output_path")"

cd "$project_root"
uv run --frozen marimo export html \
  --no-include-code \
  --force \
  --output "$output_path" \
  marimo/contig_compatibility_dashboard.py

echo "Contig compatibility dashboard written to: $output_path"
