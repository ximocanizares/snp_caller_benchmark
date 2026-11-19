#!/usr/bin/env bash
set -euo pipefail

workspace="${SNP_PIPELINE_WORKSPACE:-/workspace}"

# The image carries the toolkit's locked environment. By default a container
# also installs its workspace's own lock into it on start, as a study's
# development container always has. UV_NO_SYNC -- uv's own variable, which
# `uv run` honors too -- leaves the environment as the image built it: what a
# container started for a single job, with no network, needs, since a sync
# would download whatever the workspace's lock pins differently. It is read as
# uv reads it (clap's boolean words, any case; unset is false, set but empty
# is refused); anything else is refused here, because uv would refuse it in
# every later `uv run`.
if [[ -n "${UV_NO_SYNC+set}" ]]; then
  no_sync="$UV_NO_SYNC"
else
  no_sync=0
fi
case "${no_sync,,}" in
  1 | true | yes | on | y | t) sync_workspace=false ;;
  0 | false | no | off | n | f) sync_workspace=true ;;
  *)
    printf "ERROR UV_NO_SYNC must be true or false (1, true, yes, on / 0, false, no, off), got '%s'\n" \
      "$no_sync" >&2
    exit 2
    ;;
esac

if [[ "$sync_workspace" == true && -f "${workspace}/pyproject.toml" && -f "${workspace}/uv.lock" ]]; then
  cd "$workspace"
  uv sync --frozen
fi

exec "$@"
