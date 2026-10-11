#!/usr/bin/env bash
set -euo pipefail

CONTAINER_NAME="${SNP_PIPELINE_CONTAINER_NAME:-snp-pipeline-dev}"
CONTAINER_POP_VAR_CALLER_REPO_DIR="${SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR:-/opt/pop_var_caller}"

fail() { printf 'ERROR %s\n' "$*" >&2; exit 1; }

if [[ $# -eq 0 ]]; then
  echo "Usage: $0 --caller <caller> --manifest <manifest.yaml> --output-dir <dir> [--caller-arg ...]"
  exit 1
fi

caller=""
arguments=("$@")
for index in "${!arguments[@]}"; do
  case "${arguments[$index]}" in
    --caller) caller="${arguments[$((index + 1))]:-}" ;;
    --caller=*) caller="${arguments[$index]#--caller=}" ;;
  esac
done

container_image="$(podman container inspect --format '{{.ImageName}}' "${CONTAINER_NAME}")"
container_image_id="$(podman container inspect --format '{{.Image}}' "${CONTAINER_NAME}")"
container_image_digest="$(podman image inspect --format '{{.Digest}}' "${container_image_id}")"

# pop_var_caller's version is the commit of the checkout whose pvc it runs: the
# one the container mounts, as podman reports it, with whether its tracked files
# differ from that commit. The binary itself is measured inside the container,
# by its sha256. This used to be read from a checkout in the user's home
# directory unless SNP_PIPELINE_POP_VAR_CALLER_REPO said otherwise, a guess that
# could record one tree's commit for a run of another's.
caller_version=""
caller_tree_dirty=""
if [[ "$caller" == pop_var_caller ]]; then
  pop_var_caller_repo="$(podman container inspect \
    --format "{{range .Mounts}}{{if eq .Destination \"${CONTAINER_POP_VAR_CALLER_REPO_DIR}\"}}{{.Source}}{{end}}{{end}}" \
    "${CONTAINER_NAME}")"
  [[ -n "$pop_var_caller_repo" ]] \
    || fail "Container ${CONTAINER_NAME} mounts nothing at ${CONTAINER_POP_VAR_CALLER_REPO_DIR},
       so pop_var_caller has no checkout to run or to record. Declare
       container.pop_var_caller_repo in the workspace's config/machine.local.yaml and
       recreate the container (scripts/container.sh down, then up)."
  if [[ -n "${SNP_PIPELINE_POP_VAR_CALLER_REPO:-}" ]] \
    && [[ "$(realpath -m "$SNP_PIPELINE_POP_VAR_CALLER_REPO")" != "$(realpath -m "$pop_var_caller_repo")" ]]; then
    fail "SNP_PIPELINE_POP_VAR_CALLER_REPO (${SNP_PIPELINE_POP_VAR_CALLER_REPO}) is not the checkout
       container ${CONTAINER_NAME} mounts at ${CONTAINER_POP_VAR_CALLER_REPO_DIR}
       (${pop_var_caller_repo}). Make them agree, or unset the variable."
  fi
  caller_version="$(git -C "$pop_var_caller_repo" rev-parse HEAD)" \
    || fail "Unable to read the commit of ${pop_var_caller_repo}, the pop_var_caller
       checkout container ${CONTAINER_NAME} mounts; it is the caller version
       this run records."
  changes="$(git -C "$pop_var_caller_repo" status --porcelain --untracked-files=no)" \
    || fail "Unable to read whether ${pop_var_caller_repo} has uncommitted changes."
  caller_tree_dirty=false
  [[ -z "$changes" ]] || caller_tree_dirty=true
fi

podman exec \
  --env "SNP_PIPELINE_CONTAINER_IMAGE=${container_image}" \
  --env "SNP_PIPELINE_CONTAINER_IMAGE_ID=${container_image_id}" \
  --env "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST=${container_image_digest}" \
  --env "SNP_PIPELINE_CALLER_VERSION=${caller_version}" \
  --env "SNP_PIPELINE_CALLER_TREE_DIRTY=${caller_tree_dirty}" \
  --env "SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR=${CONTAINER_POP_VAR_CALLER_REPO_DIR}" \
  "${CONTAINER_NAME}" \
  bash -lc 'cd /workspace && uv run python -m snp_pipeline.run_caller "$@"' _ "$@"
