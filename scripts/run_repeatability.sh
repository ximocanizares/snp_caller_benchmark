#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# Where the runner runs, which is not always this repository. It resolves the
# machine configuration, its base manifests (config/manifests/) and results/
# against its working directory, and those belong to the study that owns the
# experiment. This script used to `cd` here and `uv run` from here, so since the
# repositories split it ran against the toolkit's tree -- and with the toolkit's
# interpreter, which a study's host need not have. Same defect, same fix as
# container.sh and run_trio_dashboards.sh.
workspace_root="${SNP_PIPELINE_WORKSPACE_ROOT:-$project_root}"

fail() { printf 'ERROR %s\n' "$*" >&2; exit 1; }

# Both paths are made absolute here, against the caller's directory, because
# they are checked here and used after the `cd` below: a relative one would pass
# the check and then name a different file.
[[ -d "$workspace_root" ]] \
  || fail "SNP_PIPELINE_WORKSPACE_ROOT is not a directory: ${workspace_root}"
workspace_root="$(cd "$workspace_root" && pwd)"
# The workspace's own interpreter, the one the study's host-side launchers use.
# A study declares this toolkit as an editable dependency, so its venv imports
# the same code a run from here would.
host_python="${SNP_PIPELINE_HOST_PYTHON:-${workspace_root}/.venv/bin/python}"
# Prefixed, not resolved: a venv's python is a symlink, and the venv is found
# through the path it was started by.
[[ "$host_python" == /* ]] || host_python="${PWD}/${host_python}"

# The runner starts every caller through podman -- `podman exec` into the
# development container, or `podman run` for DeepVariant -- and the container
# has no podman.
[[ "${SNP_PIPELINE_IN_CONTAINER:-0}" != "1" ]] \
  || fail "This launcher must run on the host, not inside the development container.
       The repeatability runner starts its callers with podman, which the
       container does not have."

[[ -x "$host_python" ]] \
  || fail "No interpreter at ${host_python}.
       The runner runs in the workspace (${workspace_root}) with that workspace's
       interpreter. From a study, name it as the workspace:
         SNP_PIPELINE_WORKSPACE_ROOT=\"\$PWD\" $0 $*
       and create its environment there if it has none: uv sync
       SNP_PIPELINE_HOST_PYTHON overrides the interpreter."

cd "$workspace_root"
exec "$host_python" -m snp_pipeline.repeatability_runner "$@"
