#!/usr/bin/env bash
set -euo pipefail

print_usage() {
  echo "Usage (managed, with telemetry): $0 --manifest <manifest.yaml> --output-dir <dir> [--caller-arg <arg> ...]"
  echo "Usage (raw): $0 <input_dir> <output_dir> <model_type> <ref_filename> <reads_filename> <output_vcf_filename> <output_gvcf_filename> [extra_run_deepvariant_args...]"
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

  # DeepVariant itself runs as a Podman container, so managed mode must launch
  # the orchestrator from the host instead of nesting Podman inside the dev
  # container.
  cmd=("uv" "run" "python" "-m" "snp_pipeline.run_caller" "--caller" "deepvariant" "--manifest" "$manifest" "--output-dir" "$output_dir")
  for arg in "${caller_args[@]}"; do
    cmd+=("--caller-arg" "$arg")
  done
  exec "${cmd[@]}"
fi

if [[ $# -lt 7 ]]; then
  print_usage
  exit 1
fi

INPUT_DIR="$1"
OUTPUT_DIR="$2"
MODEL_TYPE="$3"
REF_FILENAME="$4"
READS_FILENAME="$5"
OUTPUT_VCF_FILENAME="$6"
OUTPUT_GVCF_FILENAME="$7"
shift 7
DEEPVARIANT_IMAGE="${SNP_PIPELINE_CALLER_IMAGE_ID:-docker.io/google/deepvariant:1.10.0}"

mkdir -p "$OUTPUT_DIR"

podman_volumes=(
  -v "$(realpath "$INPUT_DIR")":/input:ro
  -v "$(realpath "$OUTPUT_DIR")":/output
)

if [[ -n "${SNP_PIPELINE_DEEPVARIANT_EXTRA_VOLUME:-}" ]]; then
  IFS=';' read -r -a extra_volumes <<< "${SNP_PIPELINE_DEEPVARIANT_EXTRA_VOLUME}"
  for volume in "${extra_volumes[@]}"; do
    [[ -n "$volume" ]] && podman_volumes+=(-v "$volume")
  done
fi

# Capped so that concurrent jobs cannot each take the whole machine.
podman run --rm \
  --memory="${DEEPVARIANT_MEMORY_GB:-8}g" \
  --cpus="${DEEPVARIANT_CPUS:-1}" \
  --cidfile="$OUTPUT_DIR/deepvariant.cid" \
  "${podman_volumes[@]}" \
  "$DEEPVARIANT_IMAGE" \
  /opt/deepvariant/bin/run_deepvariant \
  --model_type="$MODEL_TYPE" \
  --ref="/input/$REF_FILENAME" \
  --reads="/input/$READS_FILENAME" \
  --output_vcf="/output/$OUTPUT_VCF_FILENAME" \
  --output_gvcf="/output/$OUTPUT_GVCF_FILENAME" \
  "$@"
