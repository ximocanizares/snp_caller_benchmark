#!/usr/bin/env bash
set -euo pipefail

CONTAINER_NAME="${SNP_PIPELINE_CONTAINER_NAME:-snp-pipeline-dev}"

if [[ $# -eq 0 ]]; then
  echo "Usage: $0 --caller <caller> --manifest <manifest.yaml> --output-dir <dir> [--caller-arg ...]"
  exit 1
fi

container_image="$(podman container inspect --format '{{.ImageName}}' "${CONTAINER_NAME}")"
container_image_id="$(podman container inspect --format '{{.Image}}' "${CONTAINER_NAME}")"
container_image_digest="$(podman image inspect --format '{{.Digest}}' "${container_image_id}")"

# Every caller's version is read inside the container, where it runs:
# join_per_sample's is the commit the image's pvc was compiled from, which the
# image records (snp_pipeline.run_caller.read_pvc_commit).

podman exec \
  --env "SNP_PIPELINE_CONTAINER_IMAGE=${container_image}" \
  --env "SNP_PIPELINE_CONTAINER_IMAGE_ID=${container_image_id}" \
  --env "SNP_PIPELINE_CONTAINER_IMAGE_DIGEST=${container_image_digest}" \
  "${CONTAINER_NAME}" \
  bash -lc 'cd /workspace && uv run python -m snp_pipeline.run_caller "$@"' _ "$@"
