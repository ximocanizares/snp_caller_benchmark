#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# What gets mounted at /workspace. The dashboard reads
# `results/ibs_population_benchmark/...` relative to its working directory, so
# the workspace has to be the study that holds those tables, not the toolkit
# that holds the notebook. Same convention as run_trio_dashboards.sh and
# container.sh.
workspace_root="${SNP_PIPELINE_WORKSPACE_ROOT:-$project_root}"
image="${SNP_PIPELINE_IMAGE:-localhost/snp-pipeline:py3.13.12}"
# The container name and port the study's IBS launcher used before the
# repositories were split, so an old container is replaced, not joined.
container_name="${SNP_PIPELINE_POPULATION_DASHBOARD_CONTAINER:-giab-marimo-ibs}"
port="${SNP_PIPELINE_POPULATION_DASHBOARD_PORT:-2722}"
dashboard_host="${GIAB_DASHBOARD_HOST:-}"

if [[ -z "$dashboard_host" ]]; then
  dashboard_host="$(hostname -I 2>/dev/null | awk '{print $1}')"
fi
dashboard_host="${dashboard_host:-localhost}"

# The notebook lives in this repository whatever the workspace is. When the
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
# And what the page reads outside them, read-only at its real path: the
# machine configuration's results root, which may link into a data disk, and
# IBS_DASHBOARD_ROOT's and IBS_DASHBOARD_TABLES_ROOT's directories when they
# are set -- not the disk around them
# (scripts/dashboard_data_mounts.sh; SNP_PIPELINE_DASHBOARD_CONFIG names
# another configuration in the study, which the pages then read too).
# shellcheck source=dashboard_data_mounts.sh
source "${project_root}/scripts/dashboard_data_mounts.sh"
add_dashboard_page_mounts roots.results IBS_DASHBOARD_ROOT IBS_DASHBOARD_TABLES_ROOT

# The page takes its results root (IBS_DASHBOARD_ROOT, relative to the
# workspace; unset, the machine configuration's
# <roots.results>/ibs_population_benchmark), its table root and its scale
# bounds from IBS_DASHBOARD_* variables, and names a retired one that is still
# exported. The container sees none of this shell's environment, so every one
# that is set is passed on.
env_args=(-e "GIAB_DASHBOARD_HOST=${dashboard_host}" ${dashboard_env_args[@]+"${dashboard_env_args[@]}"})
while IFS= read -r name; do
  env_args+=(-e "${name}=${!name}")
done < <(compgen -e | grep '^IBS_DASHBOARD_' || true)

podman rm -f "$container_name" >/dev/null 2>&1 || true

podman run -d \
  --name "$container_name" \
  --network host \
  "${env_args[@]}" \
  "${mount_args[@]}" \
  -w /workspace \
  "$image" \
  uv run --frozen marimo run "${notebook_root}/marimo/population_dashboard.py" \
    --host 0.0.0.0 \
    --port "$port" \
    --headless \
    --no-token

echo "Mounted at /workspace: ${workspace_root}"
echo "Data: ${dashboard_data_mounts_note}"
echo "IBS population dashboard: http://${dashboard_host}:${port}"
