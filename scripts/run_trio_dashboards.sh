#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# What gets mounted at /workspace, which is not this repository. The dashboards
# read `results/<run_id>/...` relative to their working directory, so the
# workspace has to be the study that holds those results, not the toolkit that
# holds the notebooks. This script lived in the study until the repositories
# were split; moving it changed what it mounted, because the mount was derived
# from where the file happened to sit. Same defect, same fix as container.sh.
workspace_root="${SNP_PIPELINE_WORKSPACE_ROOT:-$project_root}"
image="${SNP_PIPELINE_IMAGE:-localhost/snp-pipeline:py3.13.12}"
trio_port="${GIAB_TRIO_DASHBOARD_PORT:-2718}"
summary_port="${GIAB_TRIO_SUMMARY_PORT:-2719}"
dashboard_host="${GIAB_DASHBOARD_HOST:-}"

if [[ -z "$dashboard_host" ]]; then
  dashboard_host="$(hostname -I 2>/dev/null | awk '{print $1}')"
fi
dashboard_host="${dashboard_host:-localhost}"

# The notebooks live in this repository whatever the workspace is. When the
# workspace is a study, this repository is mounted beside it -- at /<name>,
# which is where the study's lock resolves `../snp_caller_benchmark` from
# /workspace -- and the notebook is named by that path.
mount_args=(--volume "${workspace_root}:/workspace")
notebook_root="/workspace"
if [[ "$workspace_root" != "$project_root" ]]; then
  toolkit_mount="/$(basename "$project_root")"
  mount_args+=(--volume "${project_root}:${toolkit_mount}")
  notebook_root="$toolkit_mount"
fi

# Both pages read their tables from GIAB_TRIO_BENCHMARK_ROOT's tables/ when
# it is set (relative to the workspace), else from the machine
# configuration's <roots.results>/trio_benchmark/tables; the per-sample page
# shows only GIAB_SAMPLE_ID's sample when that is set. The containers see
# none of this shell's environment, so every one that is set is passed on.
env_args=(-e "GIAB_DASHBOARD_HOST=${dashboard_host}")
while IFS= read -r name; do
  env_args+=(-e "${name}=${!name}")
done < <(compgen -e | grep -E '^(GIAB_TRIO_BENCHMARK_ROOT|GIAB_SAMPLE_ID)$' || true)

podman rm -f giab-marimo-trio giab-marimo-summary >/dev/null 2>&1 || true

podman run -d \
  --name giab-marimo-trio \
  --network host \
  "${env_args[@]}" \
  "${mount_args[@]}" \
  -w /workspace \
  "$image" \
  uv run --frozen marimo run "${notebook_root}/marimo/trio_dashboard.py" \
    --host 0.0.0.0 \
    --port "$trio_port" \
    --headless \
    --no-token

podman run -d \
  --name giab-marimo-summary \
  --network host \
  "${env_args[@]}" \
  "${mount_args[@]}" \
  -w /workspace \
  "$image" \
  uv run --frozen marimo run "${notebook_root}/marimo/trio_summary_dashboard.py" \
    --host 0.0.0.0 \
    --port "$summary_port" \
    --headless \
    --no-token

echo "Mounted at /workspace: ${workspace_root}"
echo "Per-sample dashboard: http://${dashboard_host}:${trio_port}"
echo "Trio summary dashboard: http://${dashboard_host}:${summary_port}"
