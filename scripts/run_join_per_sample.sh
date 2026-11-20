#!/usr/bin/env bash
set -euo pipefail

CONTAINER_NAME="${SNP_PIPELINE_CONTAINER_NAME:-snp-pipeline-dev}"
# Siblings are found beside this script, through any symlink to it, never in the
# working directory: that is a study's root, which has no run_caller.sh.
script_dir="$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")"

print_usage() {
  echo "Usage (managed, with telemetry): $0 --manifest <manifest.yaml> --output-dir <dir> [--caller-arg <arg> ...]"
  echo "Usage (pipeline): $0 run-pipeline --reference <ref.fa> --alignment <sample.cram|bam> --psp-dir <dir> --output-vcf <raw.vcf.gz> --catalog <ref.repeats.parquet> (--parameters <parameters.toml>|--defaults) [--threads N] [--regions regions.bed] [extra call-from-psps args...]"
  echo "Usage (cohort fit): $0 cohort-fit --reference <ref.fa> --catalog <ref.repeats.parquet> --alignment <a.bam> --alignment <b.bam> [...] --psp-dir <dir> --output <parameters.toml> [--regions regions.bed]"
  echo "Usage (raw): $0 <pvc_args...>"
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

# The image's pvc, compiled from the commit it records
# (/usr/local/share/snp-caller-benchmark/pvc-commit; docs/container.md).
run_pvc() {
  if [[ "${SNP_PIPELINE_IN_CONTAINER:-0}" != "1" ]] && command -v podman >/dev/null 2>&1; then
    podman exec "${CONTAINER_NAME}" ${measure[@]+"${measure[@]}"} pvc "$@"
  else
    pvc "$@"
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

  cmd=("${script_dir}/run_caller.sh" "--caller" "join_per_sample" "--manifest" "$manifest" "--output-dir" "$output_dir")
  for arg in "${caller_args[@]}"; do
    cmd+=("--caller-arg" "$arg")
  done
  exec "${cmd[@]}"
fi

# Fit one cohort's parameters. Every sample must be walked over the same ground:
# psps record the regions their walk covered, and a cohort whose files disagree
# is refused rather than fitted over the ground they happen to share.
if [[ "$1" == "cohort-fit" ]]; then
  shift

  reference=""
  catalog=""
  psp_dir=""
  regions=""
  parameters=""
  alignments=()

  while [[ $# -gt 0 ]]; do
    case "$1" in
      --reference)
        reference="$2"
        shift 2
        ;;
      --catalog)
        catalog="$2"
        shift 2
        ;;
      --alignment)
        alignments+=("$2")
        shift 2
        ;;
      --psp-dir)
        psp_dir="$2"
        shift 2
        ;;
      --regions)
        regions="$2"
        shift 2
        ;;
      --output)
        parameters="$2"
        shift 2
        ;;
      *)
        echo "cohort-fit: unknown option $1" >&2
        exit 2
        ;;
    esac
  done

  if [[ -z "$reference" || -z "$catalog" || -z "$psp_dir" || -z "$parameters" || ${#alignments[@]} -eq 0 ]]; then
    echo "cohort-fit requires --reference, --catalog, --psp-dir, --output, and at least one --alignment." >&2
    exit 2
  fi
  if [[ ${#alignments[@]} -lt 2 ]]; then
    echo "cohort-fit refuses a cohort of one: there are no allele frequencies or homozygote excess to estimate from a single individual. Call that run with --defaults instead." >&2
    exit 2
  fi

  mkdir -p "$psp_dir" "$(dirname "$parameters")"

  psp_cmd=("generate-psps" "--reference" "$reference" "--catalog" "$catalog"
           "--output-dir" "$psp_dir" "--force")
  for alignment in "${alignments[@]}"; do
    psp_cmd+=("--alignment" "$alignment")
  done
  if [[ -n "$regions" ]]; then
    psp_cmd+=("--regions" "$regions")
  fi

  fit_cmd=("estimate-parameters" "--reference" "$reference" "--catalog" "$catalog"
           "--psp" "$psp_dir" "--output" "$parameters" "--force")

  run_pvc "${psp_cmd[@]}"
  run_pvc "${fit_cmd[@]}"
  exit 0
fi

if [[ "$1" == "run-pipeline" ]]; then
  shift

  reference=""
  alignment=""
  psp_dir=""
  output_vcf=""
  catalog=""
  parameters=""
  use_defaults=false
  threads=""
  regions=""
  call_args=()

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
      --psp-dir)
        psp_dir="$2"
        shift 2
        ;;
      --output-vcf)
        output_vcf="$2"
        shift 2
        ;;
      --catalog)
        catalog="$2"
        shift 2
        ;;
      --parameters)
        parameters="$2"
        shift 2
        ;;
      --defaults)
        use_defaults=true
        shift
        ;;
      --threads)
        threads="$2"
        shift 2
        ;;
      --regions)
        regions="$2"
        shift 2
        ;;
      *)
        call_args+=("$1")
        shift
        ;;
    esac
  done

  if [[ -z "$reference" || -z "$alignment" || -z "$psp_dir" || -z "$output_vcf" || -z "$catalog" ]]; then
    echo "run-pipeline requires --reference, --alignment, --psp-dir, --output-vcf, and --catalog." >&2
    print_usage
    exit 2
  fi
  if [[ -n "$parameters" && "$use_defaults" == true ]]; then
    echo "run-pipeline accepts --parameters or --defaults, not both." >&2
    exit 2
  fi
  if [[ -z "$parameters" && "$use_defaults" != true ]]; then
    echo "run-pipeline requires --parameters <file> or --defaults: the model's numbers are never implied." >&2
    exit 2
  fi

  mkdir -p "$psp_dir" "$(dirname "$output_vcf")"

  # Stage 1: walk this sample's reads once and store the evidence as a psp.
  psp_cmd=(
    "generate-psps"
    "--reference" "$reference"
    "--catalog" "$catalog"
    "--alignment" "$alignment"
    "--output-dir" "$psp_dir"
    "--force"
  )
  if [[ -n "$regions" ]]; then
    psp_cmd+=("--regions" "$regions")
  fi

  # Stage 2: call from the stored evidence. There is no --regions here: a psp
  # records the ground its walk covered, and that is what gets called. The
  # cohort fit, where there is one, happens once in `cohort-fit` rather than
  # per sample.
  call_cmd=(
    "call-from-psps"
    "--reference" "$reference"
    "--catalog" "$catalog"
    "--psp" "$psp_dir"
    "--output" "$output_vcf"
  )
  if [[ -n "$parameters" ]]; then
    call_cmd+=("--parameters" "$parameters")
  else
    call_cmd+=("--defaults")
  fi
  if [[ -n "$threads" ]]; then
    call_cmd+=("--threads" "$threads")
  fi
  call_cmd+=(${call_args[@]+"${call_args[@]}"})

  run_pvc "${psp_cmd[@]}"
  run_pvc "${call_cmd[@]}"
  exit 0
fi

run_pvc "$@"
