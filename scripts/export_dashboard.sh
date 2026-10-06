#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# Runs where it is called from -- a study's root. The page reads the machine
# configuration and its tables relative to the working directory, and a
# relative output path is the caller's. This script used to `cd` here first,
# so since the repositories split it rendered the toolkit's (absent) results
# and wrote into the toolkit's tree.
#
# The notebook and the snp_pipeline it imports are both this toolkit's, so a
# script run from another checkout or worktree does not pair this tree's page
# with the main checkout's modules. Same reasoning as container.sh's own_python.
export PYTHONPATH="${project_root}/src${PYTHONPATH:+:${PYTHONPATH}}"

usage() {
  cat <<'EOF'
Usage: export_dashboard.sh [OUTPUT_HTML]

Render the per-sample trio page to one static HTML file, from the study root.
OUTPUT_HTML defaults to <roots.results>/trio_benchmark/trio_dashboard.html,
the results root being the machine configuration's. GIAB_SAMPLE_ID fixes the
sample; GIAB_TRIO_BENCHMARK_ROOT moves the tables the page reads.
EOF
}

case "${1:-}" in
  -h | --help)
    usage
    exit 0
    ;;
esac
[[ $# -le 1 ]] || { usage >&2; exit 2; }

if [[ $# -eq 1 ]]; then
  output_path="$1"
else
  output_path="$(uv run --frozen python -m snp_pipeline.reporting.dashboard_roots \
    trio_benchmark trio_dashboard.html)"
fi

mkdir -p "$(dirname "$output_path")"

uv run --frozen marimo export html \
  --no-include-code \
  --force \
  --output "$output_path" \
  "${project_root}/marimo/trio_dashboard.py"

echo "Dashboard HTML written to: $output_path"
