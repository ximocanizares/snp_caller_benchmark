#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
image="${SNP_PIPELINE_IMAGE:-localhost/snp-pipeline:py3.13.12}"
container_name="${SNP_PIPELINE_REPEATABILITY_DASHBOARD_CONTAINER:-giab-marimo-repeatability}"
port="${SNP_PIPELINE_REPEATABILITY_DASHBOARD_PORT:-2721}"
dashboard_host="${GIAB_DASHBOARD_HOST:-localhost}"

podman rm -f "$container_name" >/dev/null 2>&1 || true
podman run -d \
  --name "$container_name" \
  --network host \
  -v "${project_root}:/workspace" \
  -w /workspace \
  "$image" \
  uv run --frozen marimo run marimo/repeatability_dashboard.py \
    --host 0.0.0.0 \
    --port "$port" \
    --headless \
    --no-token

echo "Repeatability dashboard: http://${dashboard_host}:${port}"
