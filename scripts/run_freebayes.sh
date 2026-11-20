#!/usr/bin/env bash
set -euo pipefail

CONTAINER_NAME="${SNP_PIPELINE_CONTAINER_NAME:-snp-pipeline-dev}"
# Siblings are found beside this script, through any symlink to it, never in the
# working directory: that is a study's root, which has no run_caller.sh.
script_dir="$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")"

print_usage() {
  echo "Usage (managed, with telemetry): $0 --manifest <manifest.yaml> --output-dir <dir> [--caller-arg <arg> ...]"
  echo "Usage (pipeline): $0 run-pipeline --reference <ref.fa> --alignment <sample.cram|bam> --output-vcf <raw.vcf.gz> [extra freebayes args...]"
  echo "Usage (raw): $0 <freebayes_args...>"
}

# A population stage that wants its caller's peak resident memory names a
# report file, relative to the study root (the container's working directory):
# the tool then runs under GNU time, which appends its peak resident set in KiB
# (%M; one line per command, the largest program of each). GNU time is C, so
# no interpreter's memory is inherited by the tool, as it would be under a
# Python wrapper.
measure=()
if [[ -n "${SNP_PIPELINE_MEMORY_REPORT:-}" ]]; then
  measure=(/usr/bin/time -a -f %M -o "${SNP_PIPELINE_MEMORY_REPORT}")
fi

run_freebayes() {
  if [[ "${SNP_PIPELINE_IN_CONTAINER:-0}" != "1" ]] && command -v podman >/dev/null 2>&1; then
    podman exec "${CONTAINER_NAME}" ${measure[@]+"${measure[@]}"} freebayes "$@"
  else
    freebayes "$@"
  fi
}

if [[ $# -eq 0 ]]; then
  print_usage
  exit 1
fi

if [[ "$1" == "--manifest" ]]; then
  manifest=""
  output_dir=""
  caller_args=()

  while [[ $# -gt 0 ]]; do
    case "$1" in
      --manifest)
        manifest="$2"
        shift 2
        ;;
      --output-dir)
        output_dir="$2"
        shift 2
        ;;
      --caller-arg)
        caller_args+=("$2")
        shift 2
        ;;
      *)
        echo "Unknown argument: $1" >&2
        print_usage
        exit 2
        ;;
    esac
  done

  if [[ -z "$manifest" || -z "$output_dir" ]]; then
    echo "Both --manifest and --output-dir are required in managed mode." >&2
    exit 2
  fi

  cmd=("${script_dir}/run_caller.sh" "--caller" "freebayes" "--manifest" "$manifest" "--output-dir" "$output_dir")
  for arg in "${caller_args[@]}"; do
    cmd+=("--caller-arg" "$arg")
  done
  exec "${cmd[@]}"
fi

if [[ "$1" == "run-pipeline" ]]; then
  shift

  reference=""
  alignment=""
  output_vcf=""
  freebayes_args=()

  while [[ $# -gt 0 ]]; do
    case "$1" in
      --reference)
        reference="$2"
        shift 2
        ;;
      --alignment)
        alignment="$2"
        shift 2
        ;;
      --output-vcf)
        output_vcf="$2"
        shift 2
        ;;
      *)
        freebayes_args+=("$1")
        shift
        ;;
    esac
  done

  if [[ -z "$reference" || -z "$alignment" || -z "$output_vcf" ]]; then
    echo "run-pipeline requires --reference, --alignment, and --output-vcf." >&2
    print_usage
    exit 2
  fi

  mkdir -p "$(dirname "$output_vcf")"
  run_freebayes -f "$reference" "${freebayes_args[@]}" "$alignment" | bgzip -c > "$output_vcf"
  exit 0
fi

run_freebayes "$@"
