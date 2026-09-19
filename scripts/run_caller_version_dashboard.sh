#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
image="${SNP_PIPELINE_IMAGE:-localhost/snp-pipeline:py3.13.12}"
container_name="${SNP_PIPELINE_CALLER_VERSION_DASHBOARD_CONTAINER:-giab-marimo-caller-version}"
port="${SNP_PIPELINE_CALLER_VERSION_DASHBOARD_PORT:-2723}"
dashboard_host="${GIAB_DASHBOARD_HOST:-localhost}"

podman rm -f "$container_name" >/dev/null 2>&1 || true
podman run -d \
  --name "$container_name" \
  --network host \
  -v "${project_root}:/workspace" \
  -w /workspace \
  "$image" \
  uv run --frozen marimo run marimo/caller_version_dashboard.py \
    --host 0.0.0.0 \
    --port "$port" \
    --headless \
    --no-token

echo "Caller version dashboard: http://${dashboard_host}:${port}"
