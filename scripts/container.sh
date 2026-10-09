#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# What gets mounted at /workspace, which is not always this repository. The
# callers take repo-relative paths from a study's manifest and hand them to the
# binary as /workspace/<path>, so the workspace has to be the study's root, not
# the toolkit's. This script lived in the study until the repositories were
# split; moving it changed what it mounted, because the mount was derived from
# where the file happened to sit.
workspace_root="${SNP_PIPELINE_WORKSPACE_ROOT:-$project_root}"
# The image is built from this toolkit, whatever the workspace: its
# Containerfile, with its root as the context. The Containerfile COPYs
# scripts/container-entrypoint.sh, which only the toolkit has, and installs
# what the toolkit's uv.lock pins. A study cannot be the context: its lock names
# this toolkit as an editable path dependency, ../snp_caller_benchmark, which
# lies outside a context rooted at the study, so `uv sync --frozen` finds no
# distribution there. The study's lock is applied when the container starts,
# by the entrypoint's `uv sync --frozen` in /workspace, against the toolkit
# mounted beside it.
#
# This used to build from the workspace, on the reading that the toolkit's
# Containerfile failed against its own root with a missing workspace member.
# That was the toolkit's uv.lock, still the study's from before the split and
# naming the project snp-pipeline; relocked, the toolkit builds.
image="${SNP_PIPELINE_IMAGE:-localhost/snp-pipeline:py3.13.12}"
container_name="${SNP_PIPELINE_CONTAINER_NAME:-snp-pipeline-dev}"
# Where the container sees pop_var_caller, when the machine has it. The
# path is the container's, so it is fixed; the host side is configuration.
pop_var_caller_repo_dir=/opt/pop_var_caller

# Every other mount -- data disks, the outputs carved out of them, the
# pop_var_caller checkout -- comes from the workspace's machine
# configuration. These variables used to carry one machine's paths as
# defaults, which on any other machine mounted nothing, or the wrong thing,
# without a word. Set, they are refused rather than silently ignored.
# SNP_PIPELINE_POP_VAR_CALLER_REPO is not among them: run_caller.sh and the HipSTR loci
# build check it, if set, against the checkout the container mounts, so it is
# checked against the configuration here too (see check_pop_var_caller_repo_variable).
retired_variables=(
  "SNP_PIPELINE_1000_GENOMES_ROOT:container.data_mounts.<name>.root"
  "SNP_PIPELINE_IMPUTATION_OUTPUT_ROOT:container.data_mounts.<name>.writable"
  "SNP_PIPELINE_RANDOM_SELECTED_BED_OUTPUT_ROOT:container.data_mounts.<name>.writable"
  "SNP_PIPELINE_CONTAMINATED_SELECTED_BED_OUTPUT_ROOT:container.data_mounts.<name>.writable"
  "GIAB_DATA_ROOT:container.data_mounts.<name>.root"
  "GIAB_COVERAGE_OUTPUT_ROOT:container.data_mounts.<name>.writable"
)

fail() { printf 'ERROR %s\n' "$*" >&2; exit 1; }

# The helpers this script calls are its own toolkit's, not whichever one the
# workspace's venv happens to import: a study's editable install names the
# main checkout, and a script run from another checkout or worktree would
# otherwise pair its shell half with another tree's Python half.
own_python() {
  PYTHONPATH="${project_root}/src${PYTHONPATH:+:$PYTHONPATH}" "$host_python" "$@"
}

# `podman <noun> exists` answers 0 for yes and 1 for no. Anything else is
# podman failing, which must not be read as "no": up would go on to build and
# run a container next to the one it could not see.
podman_exists() {
  local status=0
  podman "$@" || status=$?
  case "$status" in
    0 | 1) return "$status" ;;
    *) fail "podman $* failed (exit ${status}); podman cannot tell whether it
       exists, so nothing was started. Fix podman (\`podman info\`) first." ;;
  esac
}

usage() {
  cat <<EOF
Usage: $0 <build|up|down|exec|shell|test|status> [arguments...]

Mounted at /workspace: $workspace_root
Image built from:      $project_root/Containerfile
                       (this toolkit's, with its root as the context, whatever
                       the workspace; labelled with the toolkit's commit)

\`up\` also mounts what the workspace's machine configuration declares in its
optional \`container\` section (config/machine.local.yaml in the workspace, or
\$SNP_PIPELINE_CONFIG; see the toolkit's config/machine.example.yaml): data
roots read-only at their own paths, the writable outputs declared inside them,
and the pop_var_caller checkout at $pop_var_caller_repo_dir. To list them:
  cd <workspace> && .venv/bin/python -m snp_pipeline.project_config --container-mounts
\`up\` reads them with the workspace's interpreter; build, down and status do
not need it.

An existing container is started only if it mounts what \`up\` would create
now. Otherwise \`up\` refuses: run \`down\`, then \`up\`.

Environment overrides:
  SNP_PIPELINE_WORKSPACE_ROOT   the root to mount at /workspace
                                (default: this repository)
  SNP_PIPELINE_HOST_PYTHON      the interpreter that reads the configuration
                                (default: <workspace>/.venv/bin/python)
  SNP_PIPELINE_CONFIG           the machine configuration
                                (default: <workspace>/config/machine.local.yaml)
  SNP_PIPELINE_IMAGE
  SNP_PIPELINE_CONTAINER_NAME

Checked, not used for mounting:
  SNP_PIPELINE_POP_VAR_CALLER_REPO        if set, must name the checkout that
                                container.pop_var_caller_repo declares
EOF
}

# Sets `revision` and `tree_dirty`, the toolkit commit an image is built from
# and whether its tracked files differ from it, for the image's labels. Run
# records measure the image's id and digest; these lead from that id back to
# the commit. Untracked files do not count, as with `git describe --dirty`:
# they are not part of the commit, and the Containerfile copies none.
#
# A toolkit that is not its own checkout -- an unpacked archive, say -- has no
# commit, and both labels say so; one inside another repository is not
# labelled with that repository's HEAD. A checkout whose commit cannot be read
# stops the build instead, since its label would claim the same.
toolkit_revision() {
  if [[ ! -e "$project_root/.git" ]]; then
    revision=not-a-git-checkout
    tree_dirty=not-a-git-checkout
    return 0
  fi
  command -v git >/dev/null \
    || fail "git is not installed, and ${project_root} is a git checkout: the
       image is labelled with the commit it is built from. Install git."
  revision="$(git -C "$project_root" rev-parse --verify HEAD)" \
    || fail "Could not read the commit of ${project_root} (above), which the
       image is labelled with. Nothing was built."
  local changes
  changes="$(git -C "$project_root" status --porcelain --untracked-files=no)" \
    || fail "Could not tell whether ${project_root} has uncommitted changes
       (above), which the image is labelled with. Nothing was built."
  if [[ -n "$changes" ]]; then
    tree_dirty=true
  else
    tree_dirty=false
  fi
}

build_image() {
  local containerfile="$project_root/Containerfile"
  [[ -f "$containerfile" ]] \
    || fail "No Containerfile at ${containerfile}. The image is built from this
       toolkit's own Containerfile, and this checkout lacks it."
  toolkit_revision
  echo "Building ${image} from ${project_root} at ${revision} (dirty: ${tree_dirty})"
  podman build -t "$image" \
    --label "org.opencontainers.image.revision=${revision}" \
    --label "snp-caller-benchmark.tree-dirty=${tree_dirty}" \
    -f "$containerfile" "$project_root"
}

refuse_retired_variables() {
  local entry variable key
  for entry in "${retired_variables[@]}"; do
    variable="${entry%%:*}"
    key="${entry#*:}"
    if [[ -n "${!variable+set}" ]]; then
      fail "${variable} is no longer read. Declare ${key} in the machine
       configuration instead (config/machine.local.yaml in ${workspace_root};
       see the toolkit's config/machine.example.yaml), and unset ${variable}."
    fi
  done
}

# Sets `host_python` and two lists of host<TAB>destination<TAB>ro|rw lines:
# `base_mounts`, the workspace and this toolkit beside it, and
# `configured_mounts`, what the machine configuration declares.
plan_mounts() {
  [[ -d "$workspace_root" ]] \
    || fail "SNP_PIPELINE_WORKSPACE_ROOT is not a directory: ${workspace_root}"
  workspace_root="$(cd "$workspace_root" && pwd)"
  # podman --volume splits host:container:mode on colons.
  local root
  for root in "$workspace_root" "$project_root"; do
    [[ "$root" != *:* ]] \
      || fail "${root} contains a colon, which podman --volume cannot bind."
  done
  # The workspace's own interpreter, as the study's other host-side launchers
  # use: a study declares this toolkit as an editable dependency, so its venv
  # imports this configuration code. Prefixed, not resolved: a venv's python is
  # a symlink, and the venv is found through the path it was started by.
  host_python="${SNP_PIPELINE_HOST_PYTHON:-${workspace_root}/.venv/bin/python}"
  [[ "$host_python" == /* ]] || host_python="${PWD}/${host_python}"
  [[ -x "$host_python" ]] \
    || fail "No interpreter at ${host_python}.
       \`up\` reads the container's mounts from the workspace's machine
       configuration, with the workspace's interpreter. From a study, name it
       as the workspace:
         SNP_PIPELINE_WORKSPACE_ROOT=\"\$PWD\" $0 up
       and create its environment there if it has none: uv sync
       SNP_PIPELINE_HOST_PYTHON overrides the interpreter."

  base_mounts=("${workspace_root}"$'\t'/workspace$'\t'rw)
  # A study declares this toolkit as an editable path dependency -- the lock
  # says `../snp_caller_benchmark` -- and the entrypoint runs `uv sync` from
  # /workspace, so that path has to resolve inside the container. From
  # /workspace it is /<name>, and without the mount the container starts, fails
  # to sync and exits, which reads as a container that will not start rather
  # than as a dependency it cannot see.
  if [[ "$workspace_root" != "$project_root" ]]; then
    base_mounts+=("${project_root}"$'\t'"/$(basename "$project_root")"$'\t'rw)
  fi

  # Relative entries in the configuration resolve against the workspace, so
  # it is read from there.
  local listing
  listing="$(cd "$workspace_root" \
    && own_python -m snp_pipeline.project_config --container-mounts \
      --reserve /workspace --reserve "/$(basename "$project_root")")" \
    || fail "\`up\` takes its mounts from the machine configuration of
       ${workspace_root} (config/machine.local.yaml there, or
       \$SNP_PIPELINE_CONFIG). Fix what is reported above and run \`up\` again."
  configured_mounts=()
  local line
  while IFS= read -r line; do
    if [[ -n "$line" ]]; then
      configured_mounts+=("$line")
    fi
  done <<<"$listing"
}

# The host-side stages that record the pop_var_caller commit take the
# checkout from what the container mounts, and refuse a SNP_PIPELINE_POP_VAR_CALLER_REPO
# that names another. Checking it here says so before the container exists.
check_pop_var_caller_repo_variable() {
  [[ -n "${SNP_PIPELINE_POP_VAR_CALLER_REPO:-}" ]] || return 0
  local entry host destination mode configured=""
  for entry in "${configured_mounts[@]}"; do
    IFS=$'\t' read -r host destination mode <<<"$entry"
    if [[ "$destination" == "$pop_var_caller_repo_dir" ]]; then
      configured="$host"
    fi
  done
  [[ -n "$configured" ]] \
    || fail "SNP_PIPELINE_POP_VAR_CALLER_REPO is set (${SNP_PIPELINE_POP_VAR_CALLER_REPO}), but the
       machine configuration declares no container.pop_var_caller_repo, so the container
       would not mount it. Declare container.pop_var_caller_repo in
       config/machine.local.yaml in ${workspace_root}, or unset the variable."
  [[ "$(realpath -m "$configured")" == "$(realpath -m "$SNP_PIPELINE_POP_VAR_CALLER_REPO")" ]] \
    || fail "SNP_PIPELINE_POP_VAR_CALLER_REPO (${SNP_PIPELINE_POP_VAR_CALLER_REPO}) and the machine
       configuration's container.pop_var_caller_repo (${configured}) name different
       checkouts. Make them agree, or unset the variable."
}

start_container() {
  plan_mounts
  check_pop_var_caller_repo_variable
  # The container takes the host's name, so a run record made inside it
  # (run_metadata.json's host block) names the machine, not a container id.
  local host_name
  host_name="$(hostname 2>/dev/null || uname -n)"

  if podman_exists container exists "$container_name"; then
    # A container keeps the mounts it was created with. Starting one created
    # for another workspace, or before the configuration changed, would run
    # every command against a tree or a disk other than the one named.
    local status=0
    printf '%s\n' "${base_mounts[@]}" "${configured_mounts[@]}" \
      | (cd "$workspace_root" && own_python -m snp_pipeline.dev_container \
          check-mounts --engine podman --name "$container_name" --hostname "$host_name") \
      || status=$?
    case "$status" in
      0) ;;
      3) fail "Container ${container_name} exists, with other mounts or another hostname
       than \`up\` would create now (above). Recreate it: $0 down, then $0 up." ;;
      *) fail "Could not read the mounts of container ${container_name}: podman
       inspect failed or reported something unexpected (above). Nothing was
       started." ;;
    esac
    podman start "$container_name" >/dev/null
    echo "Container started: $container_name"
    return
  fi

  if podman_exists image exists "$image"; then
    # Build only when there is no image to start from. `up` is how a container
    # gets recreated after its mounts change, and rebuilding on the way is a
    # long detour that can fail for reasons that have nothing to do with the
    # mounts. `build` rebuilds on purpose.
    echo "Using existing image: $image (run '$0 build' to rebuild)"
  else
    build_image
  fi

  run_args=(
    run -d
    --name "$container_name"
    --hostname "$host_name"
    --workdir /workspace
    --env "SNP_PIPELINE_CONTAINER_NAME=$container_name"
    --env "SNP_PIPELINE_IN_CONTAINER=1"
    --env "SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR=$pop_var_caller_repo_dir"
  )
  local entry host destination mode
  for entry in "${base_mounts[@]}"; do
    IFS=$'\t' read -r host destination mode <<<"$entry"
    run_args+=(--volume "$host:$destination")
  done
  for entry in "${configured_mounts[@]}"; do
    IFS=$'\t' read -r host destination mode <<<"$entry"
    # Writable outputs are created here, so podman has a directory to bind.
    if [[ "$mode" == rw ]]; then
      mkdir -p "$host"
    fi
    run_args+=(--volume "$host:$destination:$mode")
  done
  run_args+=("$image")

  podman "${run_args[@]}" >/dev/null
  echo "Container started: $container_name"
}

command="${1:-}"
case "$command" in
  build)
    build_image
    ;;
  up)
    refuse_retired_variables
    start_container
    ;;
  down)
    podman rm --force "$container_name"
    ;;
  exec)
    shift
    podman exec "$container_name" "$@"
    ;;
  shell)
    podman exec -it "$container_name" bash
    ;;
  test)
    podman exec "$container_name" uv run --frozen --extra dev pytest
    ;;
  status)
    podman ps -a --filter "name=^${container_name}$" \
      --format 'table {{.Names}}\t{{.Image}}\t{{.Status}}'
    ;;
  *)
    usage
    exit 2
    ;;
esac
