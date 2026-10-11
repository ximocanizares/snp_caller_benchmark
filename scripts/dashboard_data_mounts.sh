# Sourced by the dashboard launchers (scripts/run_*dashboard*.sh), not run.
#
# A page reads directories the machine configuration may put on a data disk --
# its results root, reached through a link from the study's results/ into the
# disk, say. A container that mounts only the study and the toolkit sees a
# dangling link there, and the page shows no tables. So each launcher also
# mounts what its page reads, and only that: the real path of each directory,
# read-only at that same path, where the link from /workspace resolves inside
# the container too. Not the data roots around them: a disk may hold another
# project's files, which no page has any business reading. A directory already
# inside the study or the toolkit (mounted anyway), or inside another one
# listed, is not mounted again. The listing is
# `project_config --page-mounts`, and each launcher says what its page reads:
#
#   add_dashboard_page_mounts roots.results GIAB_TRIO_BENCHMARK_ROOT
#
# `roots.<name>` is a root of the machine configuration (source, data or
# results); any other word is the page's own root variable, mounted when it is
# set (relative to the study, as the page reads it). A directory that does not
# exist is not mounted, and the launcher's `Data:` line names it; one whose
# real path would cover or lie inside /workspace or the toolkit's mount, or that
# podman cannot be handed, stops the launcher before any container is replaced.
#
# The configuration is the study's own config/machine.local.yaml, the file the
# pages read inside the container (/workspace/config/machine.local.yaml), or
# the one SNP_PIPELINE_DASHBOARD_CONFIG names: relative to the study, or an
# absolute path inside it. That one is also handed to every container as
# SNP_PIPELINE_CONFIG=/workspace/<path>, so the pages read the same file; one
# outside the study is refused, since no container could see it.
# SNP_PIPELINE_CONFIG itself names a host path and is not read. A study without
# the file mounts no data, and the launcher says so. It is read with the
# study's interpreter (SNP_PIPELINE_HOST_PYTHON overrides it, relative to where
# the launcher was started), importing this toolkit's own configuration code.
#
# Expects project_root, workspace_root and the array mount_args; appends to
# mount_args, and sets dashboard_env_args (for every container) and
# dashboard_data_mounts_note.

add_dashboard_page_mounts() {
  local workspace_abs workspace_physical
  workspace_abs="$(cd "$workspace_root" && pwd)"
  workspace_physical="$(cd "$workspace_root" && pwd -P)"

  local requested="${SNP_PIPELINE_DASHBOARD_CONFIG:-}" relative
  dashboard_env_args=()
  if [[ -z "$requested" ]]; then
    relative="config/machine.local.yaml"
  else
    if [[ "$requested" != /* ]]; then
      relative="${requested#./}"
    elif [[ "$requested" == "$workspace_abs"/* ]]; then
      relative="${requested#"$workspace_abs"/}"
    elif [[ "$requested" == "$workspace_physical"/* ]]; then
      relative="${requested#"$workspace_physical"/}"
    else
      relative=""
    fi
    if [[ -z "$relative" || "/${relative}/" == */../* ]]; then
      printf 'ERROR SNP_PIPELINE_DASHBOARD_CONFIG is %s, which is not inside the study (%s).\n' \
        "$requested" "$workspace_abs" >&2
      printf '      The pages read it in the container, which sees the study only, at /workspace.\n' >&2
      printf '      Put the file in the study and name it relative to it (config/<name>.yaml). Nothing was started.\n' >&2
      exit 1
    fi
    dashboard_env_args=(-e "SNP_PIPELINE_CONFIG=/workspace/${relative}")
  fi

  local machine_config="${workspace_abs}/${relative}"
  if [[ ! -f "$machine_config" ]]; then
    dashboard_data_mounts_note="no data mounts (${machine_config} does not exist)"
    return 0
  fi
  local host_python="${SNP_PIPELINE_HOST_PYTHON:-${workspace_abs}/.venv/bin/python}"
  [[ "$host_python" == /* ]] || host_python="${PWD}/${host_python}"
  if [[ ! -x "$host_python" ]]; then
    printf 'ERROR No interpreter at %s.\n' "$host_python" >&2
    printf '      The launcher reads what to mount from %s with the study'"'"'s interpreter.\n' \
      "$machine_config" >&2
    printf '      Create its environment there (uv sync), or name one with SNP_PIPELINE_HOST_PYTHON.\n' >&2
    exit 1
  fi

  local reads=() word
  for word in "$@"; do
    if [[ "$word" == roots.* ]]; then
      reads+=(--page-root "${word#roots.}")
    elif [[ -n "${!word:-}" ]]; then
      reads+=(--also "${!word}")
    fi
  done

  local listing
  if ! listing="$(cd "$workspace_abs" \
    && PYTHONPATH="${project_root}/src${PYTHONPATH:+:$PYTHONPATH}" "$host_python" \
      -m snp_pipeline.project_config --config "$machine_config" --page-mounts \
      ${reads[@]+"${reads[@]}"} \
      --visible "$workspace_abs" --visible "$project_root" \
      --reserve /workspace --reserve "/$(basename "$project_root")")"; then
    printf 'ERROR What the page reads could not be mounted (above), from %s. Nothing was started.\n' \
      "$machine_config" >&2
    exit 1
  fi

  local host destination mode mounted="" absent="" count=0
  while IFS=$'\t' read -r host destination mode; do
    [[ -n "$host" ]] || continue
    if [[ "$mode" == absent ]]; then
      absent+="${absent:+, }${host}"
      continue
    fi
    mount_args+=(--volume "${host}:${destination}:ro")
    mounted+="${mounted:+, }${host}"
    count=$((count + 1))
  done <<<"$listing"

  if ((count)); then
    dashboard_data_mounts_note="${count} read-only mount(s) (${mounted}) from ${relative}"
  elif [[ -n "$absent" ]]; then
    dashboard_data_mounts_note="no data mounts from ${relative}"
  else
    dashboard_data_mounts_note="no data mounts: what the page reads is in the study or the toolkit (${relative})"
  fi
  if [[ -n "$absent" ]]; then
    dashboard_data_mounts_note+="; not mounted, absent: ${absent}"
  fi
}
