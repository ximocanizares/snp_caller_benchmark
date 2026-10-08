#!/usr/bin/env bash
set -euo pipefail

CONTAINER_NAME="${SNP_PIPELINE_CONTAINER_NAME:-snp-pipeline-dev}"
# Siblings are found beside this script, through any symlink to it, never in the
# working directory: that is a study's root, which has no run_caller.sh.
script_dir="$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")"
POP_VAR_CALLER_REPO_DIR="${SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR:-/opt/pop_var_caller}"

print_usage() {
  echo "Usage (managed, with telemetry): $0 --manifest <manifest.yaml> --output-dir <dir> [--caller-arg <arg> ...]"
  echo "Usage (pipeline): $0 run-pipeline --reference <ref.fa> --alignment <sample.cram|bam> --psp <sample.psp> --output-vcf <raw.vcf.gz> [--threads N] [--regions regions.bed] [--pileup-over-contigs] [--pileup-arg <arg> ...] [extra var-calling args...]"
  echo "Usage (raw): $0 <pop_var_caller_args...>"
}

run_pop_var_caller() {
  if [[ "${SNP_PIPELINE_IN_CONTAINER:-0}" != "1" ]] && command -v podman >/dev/null 2>&1; then
    podman exec "${CONTAINER_NAME}" bash -lc '
      set -euo pipefail
      if [[ ! -d "'"${POP_VAR_CALLER_REPO_DIR}"'" ]]; then
        echo "Missing mounted directory: '"${POP_VAR_CALLER_REPO_DIR}"'" >&2
        exit 1
      fi

      cd "'"${POP_VAR_CALLER_REPO_DIR}"'"
      cargo run --release --bin pop_var_caller -- "$@"
    ' _ "$@"
  else
    if [[ ! -d "${POP_VAR_CALLER_REPO_DIR}" ]]; then
      echo "Missing mounted directory: ${POP_VAR_CALLER_REPO_DIR}" >&2
      exit 1
    fi

    cd "${POP_VAR_CALLER_REPO_DIR}"
    cargo run --release --bin pop_var_caller -- "$@"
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

  cmd=("${script_dir}/run_caller.sh" "--caller" "pop_var_caller" "--manifest" "$manifest" "--output-dir" "$output_dir")
  for arg in "${caller_args[@]}"; do
    cmd+=("--caller-arg" "$arg")
  done
  exec "${cmd[@]}"
fi

# One sample, end to end: pileup walks its reads once into a psp, and
# var-calling calls that psp. Both stages are restricted to the same regions.
# --pileup-arg <arg> passes one argument to pileup; any other unknown argument
# goes to var-calling. --pileup-over-contigs walks whole the contigs --regions
# names, and restricts only var-calling to the regions.
if [[ "$1" == "run-pipeline" ]]; then
  shift

  reference=""
  alignment=""
  psp=""
  output_vcf=""
  threads=""
  regions=""
  pileup_over_contigs=false
  pileup_args=()
  var_calling_args=()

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
      --psp)
        psp="$2"
        shift 2
        ;;
      --output-vcf)
        output_vcf="$2"
        shift 2
        ;;
      --threads)
        threads="$2"
        shift 2
        ;;
      --regions)
        regions="$2"
        shift 2
        ;;
      --pileup-arg)
        pileup_args+=("$2")
        shift 2
        ;;
      --pileup-over-contigs)
        pileup_over_contigs=true
        shift
        ;;
      --catalog|--parameters|--defaults|--psp-dir)
        # The walk/fit/call pipeline's options: the current caller has no
        # repeat catalog, no cohort fit and one psp file per sample.
        echo "run-pipeline: $1 belongs to pop_var_caller's retired pipeline; the current one takes none of --catalog, --parameters, --defaults or --psp-dir." >&2
        exit 2
        ;;
      *)
        var_calling_args+=("$1")
        shift
        ;;
    esac
  done

  for required in reference alignment psp output_vcf; do
    if [[ -z "${!required}" ]]; then
      echo "run-pipeline requires --${required//_/-}." >&2
      print_usage
      exit 2
    fi
  done

  if [[ "$pileup_over_contigs" == true && -z "$regions" ]]; then
    echo "run-pipeline: --pileup-over-contigs walks the contigs --regions names; give --regions." >&2
    exit 2
  fi

  mkdir -p "$(dirname "$psp")" "$(dirname "$output_vcf")"

  threads_args=()
  if [[ -n "$threads" ]]; then
    threads_args+=("--threads" "$threads")
  fi
  pileup_regions="$regions"
  if [[ "$pileup_over_contigs" == true ]]; then
    # pileup is several times slower over a fragmented BED than over the same
    # bases as one interval, and var-calling restricts a psp to any BED: walk
    # each contig the regions name whole, in the reference's order, and call
    # the regions.
    pileup_regions="${psp%.psp}.pileup_regions.bed"
    awk 'BEGIN { FS = OFS = "\t" }
         NR == FNR { if ($1 !~ /^(#|track|browser)/ && NF >= 3) wanted[$1] = 1; next }
         ($1 in wanted) { print $1, 0, $2 }' "$regions" "${reference}.fai" > "$pileup_regions"
  fi
  pileup_regions_args=()
  var_calling_regions_args=()
  if [[ -n "$regions" ]]; then
    pileup_regions_args+=("--regions" "$pileup_regions")
    var_calling_regions_args+=("--regions" "$regions")
  fi

  pileup_cmd=("pileup" "--reference" "$reference" "--output" "$psp"
              ${threads_args[@]+"${threads_args[@]}"} ${pileup_regions_args[@]+"${pileup_regions_args[@]}"}
              ${pileup_args[@]+"${pileup_args[@]}"} "$alignment")
  var_calling_cmd=("var-calling" "--reference" "$reference" "--output" "$output_vcf"
                   ${threads_args[@]+"${threads_args[@]}"} ${var_calling_regions_args[@]+"${var_calling_regions_args[@]}"}
                   ${var_calling_args[@]+"${var_calling_args[@]}"} "$psp")

  run_pop_var_caller "${pileup_cmd[@]}"
  run_pop_var_caller "${var_calling_cmd[@]}"
  exit 0
fi

run_pop_var_caller "$@"
