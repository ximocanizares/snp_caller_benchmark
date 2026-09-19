#!/usr/bin/env bash
set -euo pipefail

CONTAINER_NAME="${SNP_PIPELINE_CONTAINER_NAME:-snp-pipeline-dev}"
JOIN_REPO_DIR="${SNP_PIPELINE_JOIN_REPO:-${HOME}/devel/join_per_sample_vcfs}"
CONTAINER_JOIN_REPO_DIR="${SNP_PIPELINE_JOIN_REPO_DIR:-/opt/join_per_sample_vcfs}"

if [[ $# -eq 0 ]]; then
  echo "Usage: $0 --caller <caller> --manifest <manifest.yaml> --output-dir <dir> [--caller-arg ...]"
  exit 1
fi

container_image="$(podman container inspect --format '{{.ImageName}}' "${CONTAINER_NAME}")"
container_image_id="$(podman container inspect --format '{{.Image}}' "${CONTAINER_NAME}")"
container_image_digest="$(podman image inspect --format '{{.Digest}}' "${container_image_id}")"
caller_version=""
if [[ -d "${JOIN_REPO_DIR}/.git" ]]; then
  caller_version="$(git -C "${JOIN_REPO_DIR}" rev-parse HEAD)"
fi

podman exec \
  --env "SNP_PIPELINE_CONTAINER_IMAGE=${container_image}" \
  --env "SNP_PIPELINE_CONTAINER_IMAGE_ID=${container_image_id}" \
  --env "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST=${container_image_digest}" \
  --env "SNP_PIPELINE_CALLER_VERSION=${caller_version}" \
  --env "SNP_PIPELINE_JOIN_REPO_DIR=${CONTAINER_JOIN_REPO_DIR}" \
  "${CONTAINER_NAME}" \
  bash -lc 'cd /workspace && uv run python -m snp_pipeline.run_caller "$@"' _ "$@"
