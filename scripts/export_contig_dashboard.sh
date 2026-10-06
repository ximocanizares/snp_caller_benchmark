#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# Runs where it is called from -- a study's root. The page lists
# `config/manifests/*.yaml` relative to the working directory, and a relative
# output path is the caller's. This script used to `cd` here first, so since
# the repositories split it listed the toolkit's (absent) manifests and wrote
# into the toolkit's tree.
#
# The notebook and the snp_pipeline it imports are both this toolkit's, so a
# script run from another checkout or worktree does not pair this tree's page
# with the main checkout's modules. Same reasoning as container.sh's own_python.
export PYTHONPATH="${project_root}/src${PYTHONPATH:+:${PYTHONPATH}}"

usage() {
  cat <<'EOF'
Usage: export_contig_dashboard.sh [OUTPUT_HTML]

Render the contig compatibility page to one static HTML file, from the study
root. OUTPUT_HTML defaults to <roots.results>/contig_compatibility_dashboard.html,
the results root being the machine configuration's. CONTIG_DASHBOARD_MANIFEST
names the manifest the page opens (config/manifests/<name>.yaml).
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
    contig_compatibility_dashboard.html)"
fi

mkdir -p "$(dirname "$output_path")"

uv run --frozen marimo export html \
  --no-include-code \
  --force \
  --output "$output_path" \
  "${project_root}/marimo/contig_compatibility_dashboard.py"

echo "Contig compatibility dashboard written to: $output_path"
