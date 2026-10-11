#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# What gets mounted at /workspace. The page lists `config/manifests/*.yaml`
# relative to its working directory and inspects the files each manifest
# names, relative to it too, so the workspace has to be the study that holds
# them, not the toolkit that holds the notebook. Same convention as
# run_trio_dashboards.sh and container.sh.
workspace_root="${SNP_PIPELINE_WORKSPACE_ROOT:-$project_root}"
image="${SNP_PIPELINE_IMAGE:-localhost/snp-pipeline:py3.13.12}"
# The container name and port the page was served on by hand before it had a
# launcher, so a container started that way is replaced, not joined.
container_name="${SNP_PIPELINE_CONTIG_DASHBOARD_CONTAINER:-giab-marimo-contig}"
port="${SNP_PIPELINE_CONTIG_DASHBOARD_PORT:-2725}"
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
# page reads no results, but its manifests name inputs under the machine
# configuration's source and data roots, which may link into a data disk
# (scripts/dashboard_data_mounts.sh; SNP_PIPELINE_DASHBOARD_CONFIG names
# another configuration in the study).
# shellcheck source=dashboard_data_mounts.sh
source "${project_root}/scripts/dashboard_data_mounts.sh"
add_dashboard_page_mounts roots.source roots.data

# The page opens the manifest CONTIG_DASHBOARD_MANIFEST names
# (`config/manifests/<name>.yaml`) first when it is set, else the first in
# name order. The container sees none of this shell's environment, so every
# CONTIG_DASHBOARD_* variable that is set is passed on.
env_args=(-e "GIAB_DASHBOARD_HOST=${dashboard_host}" ${dashboard_env_args[@]+"${dashboard_env_args[@]}"})
while IFS= read -r name; do
  env_args+=(-e "${name}=${!name}")
done < <(compgen -e | grep -E '^CONTIG_DASHBOARD_' || true)

podman rm -f "$container_name" >/dev/null 2>&1 || true

podman run -d \
  --name "$container_name" \
  --network host \
  "${env_args[@]}" \
  "${mount_args[@]}" \
  -w /workspace \
  "$image" \
  uv run --frozen marimo run "${notebook_root}/marimo/contig_compatibility_dashboard.py" \
    --host 0.0.0.0 \
    --port "$port" \
    --headless \
    --no-token

echo "Mounted at /workspace: ${workspace_root}"
echo "Data: ${dashboard_data_mounts_note}"
echo "Contig compatibility dashboard: http://${dashboard_host}:${port}"
