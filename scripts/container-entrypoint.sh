#!/usr/bin/env bash
set -euo pipefail

workspace="${SNP_PIPELINE_WORKSPACE:-/workspace}"

if [[ -f "${workspace}/pyproject.toml" && -f "${workspace}/uv.lock" ]]; then
  cd "$workspace"
  uv sync --frozen
fi

exec "$@"
