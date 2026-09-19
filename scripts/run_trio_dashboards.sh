#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
image="${SNP_PIPELINE_IMAGE:-localhost/snp-pipeline:py3.13.12}"
trio_port="${GIAB_TRIO_DASHBOARD_PORT:-2718}"
summary_port="${GIAB_TRIO_SUMMARY_PORT:-2719}"
dashboard_host="${GIAB_DASHBOARD_HOST:-}"

if [[ -z "$dashboard_host" ]]; then
  dashboard_host="$(hostname -I 2>/dev/null | awk '{print $1}')"
fi
dashboard_host="${dashboard_host:-localhost}"

podman rm -f giab-marimo-trio giab-marimo-summary >/dev/null 2>&1 || true

podman run -d \
  --name giab-marimo-trio \
  --network host \
  -e "GIAB_DASHBOARD_HOST=${dashboard_host}" \
  -v "${project_root}:/workspace" \
  -w /workspace \
  "$image" \
  uv run --frozen marimo run marimo/trio_dashboard.py \
    --host 0.0.0.0 \
    --port "$trio_port" \
    --headless \
    --no-token

podman run -d \
  --name giab-marimo-summary \
  --network host \
  -e "GIAB_DASHBOARD_HOST=${dashboard_host}" \
  -v "${project_root}:/workspace" \
  -w /workspace \
  "$image" \
  uv run --frozen marimo run marimo/trio_summary_dashboard.py \
    --host 0.0.0.0 \
    --port "$summary_port" \
    --headless \
    --no-token

echo "Per-sample dashboard: http://${dashboard_host}:${trio_port}"
echo "Trio summary dashboard: http://${dashboard_host}:${summary_port}"
