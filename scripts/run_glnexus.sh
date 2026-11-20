#!/usr/bin/env bash
set -euo pipefail

CONTAINER_NAME="${SNP_PIPELINE_CONTAINER_NAME:-snp-pipeline-dev}"

print_usage() {
  echo "Usage: $0 --config <preset> --bed <regions.bed> --list <gvcfs.list> --output-bcf <cohort.bcf> --output-vcf <raw.vcf.gz> [--threads N]"
}

config=""
bed=""
list=""
output_bcf=""
output_vcf=""
threads="1"
# Conservative: a job that was told nothing should not assume the machine.
mem_gbytes="4"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --config)
      config="$2"
      shift 2
      ;;
    --bed)
      bed="$2"
      shift 2
      ;;
    --list)
      list="$2"
      shift 2
      ;;
    --output-bcf)
      output_bcf="$2"
      shift 2
      ;;
    --output-vcf)
      output_vcf="$2"
      shift 2
      ;;
    --mem-gbytes)
      mem_gbytes="$2"
      shift 2
      ;;
    --threads)
      threads="$2"
      shift 2
      ;;
    *)
      echo "Unknown argument: $1" >&2
      print_usage
      exit 2
      ;;
  esac
done

if [[ -z "$config" || -z "$bed" || -z "$list" || -z "$output_bcf" || -z "$output_vcf" ]]; then
  print_usage >&2
  exit 2
fi

mkdir -p "$(dirname "$output_bcf")" "$(dirname "$output_vcf")"

run_pipeline() {
  set -euo pipefail
  command -v glnexus_cli >/dev/null 2>&1 || {
    echo "glnexus_cli is not available in PATH. Install GLnexus in the execution container." >&2
    exit 127
  }
  command -v bcftools >/dev/null 2>&1 || {
    echo "bcftools is not available in PATH." >&2
    exit 127
  }
  command -v bgzip >/dev/null 2>&1 || {
    echo "bgzip is not available in PATH." >&2
    exit 127
  }
  command -v tabix >/dev/null 2>&1 || {
    echo "tabix is not available in PATH." >&2
    exit 127
  }
  scratch_dir="${output_bcf}.db"
  rm -rf "$scratch_dir"
  rm -f "$output_bcf" "$output_vcf" "${output_vcf}.tbi"
  # Without this GLnexus sizes its cache from TOTAL system memory, unaware
  # that sibling partitions are doing the same. Several of those at once is
  # a reliable OOM, and the kill lands mid-write.
  glnexus_cli --dir "$scratch_dir" --config "$config" --bed "$bed" \
    --list "$list" --threads "$threads" --mem-gbytes "$mem_gbytes" > "$output_bcf"
  bcftools view "$output_bcf" | bgzip -@ "$threads" -c > "$output_vcf"
  tabix -f -p vcf "$output_vcf"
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

if [[ "${SNP_PIPELINE_IN_CONTAINER:-0}" != "1" ]] && command -v podman >/dev/null 2>&1; then
  podman exec \
    --env SNP_PIPELINE_IN_CONTAINER=1 \
    "${CONTAINER_NAME}" \
    ${measure[@]+"${measure[@]}"} \
    bash -lc "cd /workspace && $(declare -f run_pipeline) && config=$(printf '%q' "$config") bed=$(printf '%q' "$bed") list=$(printf '%q' "$list") output_bcf=$(printf '%q' "$output_bcf") output_vcf=$(printf '%q' "$output_vcf") threads=$(printf '%q' "$threads") mem_gbytes=$(printf '%q' "$mem_gbytes") run_pipeline"
else
  run_pipeline
fi
