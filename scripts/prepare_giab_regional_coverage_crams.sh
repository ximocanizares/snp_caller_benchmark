#!/usr/bin/env bash
set -Eeuo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_root"

samples=(HG002 HG003 HG004)
coverages=(30)
seeds=(42 43 44)
threads="${GIAB_COVERAGE_THREADS:-2}"
force=false
check_only=false

usage() {
  cat <<'EOF'
Usage: ./scripts/prepare_giab_regional_coverage_crams.sh [options]

Generate deterministic GIAB CRAMs restricted to each sample's confident
autosomal BED. By default, creates the missing 30x matrix for HG002, HG003,
HG004 and seeds 42, 43, 44.

Options:
  --sample-id HG002     Select one sample; repeatable
  --coverage 30         Select one target coverage; repeatable
  --seed 42             Select one downsampling seed; repeatable
  --threads N           Threads for each samtools command (default: 2)
  --force               Replace complete or partial selected outputs
  --check-only          Validate inputs and print the execution plan
  -h, --help            Show this help

Run from a byobu window on the host:
  ./scripts/container.sh exec bash -lc \
    'cd /workspace && ./scripts/prepare_giab_regional_coverage_crams.sh'
EOF
}

selected_samples=()
selected_coverages=()
selected_seeds=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --sample-id)
      selected_samples+=("$2")
      shift 2
      ;;
    --coverage)
      selected_coverages+=("$2")
      shift 2
      ;;
    --seed)
      selected_seeds+=("$2")
      shift 2
      ;;
    --threads)
      threads="$2"
      shift 2
      ;;
    --force)
      force=true
      shift
      ;;
    --check-only)
      check_only=true
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

if [[ ${#selected_samples[@]} -gt 0 ]]; then
  samples=("${selected_samples[@]}")
fi
if [[ ${#selected_coverages[@]} -gt 0 ]]; then
  coverages=("${selected_coverages[@]}")
fi
if [[ ${#selected_seeds[@]} -gt 0 ]]; then
  seeds=("${selected_seeds[@]}")
fi

[[ "$threads" =~ ^[1-9][0-9]*$ ]] || {
  echo "--threads must be a positive integer." >&2
  exit 2
}
for sample in "${samples[@]}"; do
  [[ "$sample" =~ ^HG00[234]$ ]] || {
    echo "Unsupported GIAB sample: $sample" >&2
    exit 2
  }
done
for coverage in "${coverages[@]}"; do
  [[ "$coverage" =~ ^[0-9]+([.][0-9]+)?$ ]] || {
    echo "Invalid coverage: $coverage" >&2
    exit 2
  }
done
for seed in "${seeds[@]}"; do
  [[ "$seed" =~ ^[0-9]+$ ]] || {
    echo "Invalid seed: $seed" >&2
    exit 2
  }
done

reference="source/genome/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna"
output_root="source/coverage_regions"
log_dir="${GIAB_COVERAGE_LOG_DIR:-results/giab_coverage_logs}"
log_path="${log_dir}/prepare_giab_regional_coverage_crams.log"
lock_path="results/.prepare_giab_regional_coverage_crams.lock"

mkdir -p "$log_dir" results
exec > >(tee -a "$log_path") 2>&1
exec 9>"$lock_path"
if ! flock -n 9; then
  echo "Another GIAB regional coverage preparation is already running." >&2
  exit 1
fi

temporary_cram=""
cleanup() {
  status=$?
  if [[ -n "$temporary_cram" ]]; then
    rm -f -- "$temporary_cram" "${temporary_cram}.crai"
  fi
  echo "[$(date -Is)] Finished with status ${status}. Log: ${log_path}"
}
trap cleanup EXIT
trap 'exit 130' INT TERM

for command_name in samtools python; do
  command -v "$command_name" >/dev/null || {
    echo "Required command is unavailable: $command_name" >&2
    exit 1
  }
done
for path in "$reference" "${reference}.fai"; do
  [[ -s "$path" ]] || {
    echo "Missing or empty reference input: $path" >&2
    exit 1
  }
done

echo "[$(date -Is)] Samples: ${samples[*]}"
echo "[$(date -Is)] Coverages: ${coverages[*]}x; seeds: ${seeds[*]}"
echo "[$(date -Is)] Threads: ${threads}; output: ${output_root}"
df -h "$output_root" | tail -n 1

for sample in "${samples[@]}"; do
  input_bam="source/samples/${sample}/${sample}.GRCh38.300x_rg.bam"
  input_index="${input_bam}.bai"
  regions_bed="source/samples/${sample}/${sample}_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
  for path in "$input_bam" "$input_index" "$regions_bed"; do
    [[ -s "$path" ]] || {
      echo "Missing or empty input for ${sample}: $path" >&2
      exit 1
    }
  done

  header_samples="$(
    samtools view -H "$input_bam" |
      awk -F '\t' '$1 == "@RG" {for (i=2; i<=NF; i++) if ($i ~ /^SM:/) print substr($i, 4)}' |
      sort -u
  )"
  [[ "$header_samples" == "$sample" ]] || {
    echo "Unexpected SM tag(s) for ${sample}: ${header_samples}" >&2
    exit 1
  }

  if [[ "$check_only" == true ]]; then
    for coverage in "${coverages[@]}"; do
      label="${coverage//./p}x"
      for seed in "${seeds[@]}"; do
        output_cram="${output_root}/${sample}/${sample}.${label}.seed${seed}.regions.cram"
        output_index="${output_cram}.crai"
        metadata="${output_root}/${sample}/${sample}.${label}.seed${seed}.regions.coverage.json"
        state="missing"
        if [[ -s "$output_cram" && -s "$output_index" && -s "$metadata" ]]; then
          state="complete"
        elif [[ -e "$output_cram" || -e "$output_index" || -e "$metadata" ]]; then
          state="partial"
        fi
        echo "[$(date -Is)] PLAN ${state} ${sample} ${label} seed${seed} -> ${output_cram}"
      done
    done
    continue
  fi

  echo "[$(date -Is)] ${sample}: measuring source coverage"
  source_stats="$(
    samtools bedcov --reference "$reference" "$regions_bed" "$input_bam" |
      awk 'BEGIN{bases=0; depth=0}
           NF>=4 {bases += $3-$2; depth += $NF}
           END{if (bases == 0) exit 2; printf "%.12f\t%.0f\t%.0f\n", depth/bases, bases, depth}'
  )"
  source_coverage="$(cut -f1 <<<"$source_stats")"
  covered_bases="$(cut -f2 <<<"$source_stats")"
  source_depth_sum="$(cut -f3 <<<"$source_stats")"
  echo "[$(date -Is)] ${sample}: source=${source_coverage}x bases=${covered_bases}"

  output_dir="${output_root}/${sample}"
  mkdir -p "$output_dir"
  for coverage in "${coverages[@]}"; do
    label="${coverage//./p}x"
    for seed in "${seeds[@]}"; do
      output_cram="${output_dir}/${sample}.${label}.seed${seed}.regions.cram"
      output_index="${output_cram}.crai"
      metadata="${output_dir}/${sample}.${label}.seed${seed}.regions.coverage.json"

      if [[ -s "$output_cram" && -s "$output_index" && -s "$metadata" && "$force" == false ]]; then
        samtools quickcheck "$output_cram"
        echo "[$(date -Is)] SKIP complete ${sample} ${label} seed${seed}"
        continue
      fi
      if [[ "$force" == false && ( -e "$output_cram" || -e "$output_index" || -e "$metadata" ) ]]; then
        echo "Partial output exists for ${sample} ${label} seed${seed}; use --force." >&2
        exit 1
      fi

      fraction="$(
        python -c 'import sys
source = float(sys.argv[1])
target = float(sys.argv[2])
if not 0 < target <= source:
    raise SystemExit(f"target {target:g}x is incompatible with source {source:.3f}x")
print(f"{target / source:.12f}")' "$source_coverage" "$coverage"
      )"
      sampling_arg="$(
        python -c 'import sys
seed = int(sys.argv[1])
fraction = float(sys.argv[2])
digits = f"{fraction:.12f}".split(".", 1)[1]
print(f"{seed}.{digits}")' "$seed" "$fraction"
      )"

      if [[ "$force" == true ]]; then
        rm -f -- "$output_cram" "$output_index" "$metadata"
      fi
      temporary_cram="${output_dir}/.${sample}.${label}.seed${seed}.$$.tmp.cram"
      echo "[$(date -Is)] RUN ${sample} ${label} seed${seed} fraction=${fraction}"
      samtools view \
        -@ "$threads" -T "$reference" -L "$regions_bed" -h -s "$sampling_arg" "$input_bam" |
        samtools view -@ "$threads" -C -T "$reference" -o "$temporary_cram" -
      samtools index -@ "$threads" "$temporary_cram"
      samtools quickcheck "$temporary_cram"

      achieved_stats="$(
        samtools bedcov --reference "$reference" "$regions_bed" "$temporary_cram" |
          awk 'BEGIN{bases=0; depth=0}
               NF>=4 {bases += $3-$2; depth += $NF}
               END{if (bases == 0) exit 2; printf "%.12f\t%.0f\n", depth/bases, depth}'
      )"
      achieved_coverage="$(cut -f1 <<<"$achieved_stats")"
      achieved_depth_sum="$(cut -f2 <<<"$achieved_stats")"

      mv "$temporary_cram" "$output_cram"
      mv "${temporary_cram}.crai" "$output_index"
      temporary_cram=""
      python -c 'import json, sys
from pathlib import Path
(
    metadata, sample, input_bam, reference, regions_bed, source_coverage,
    target_coverage, achieved_coverage, covered_bases, source_depth_sum,
    achieved_depth_sum, fraction, seed, threads, output_cram, output_index,
) = sys.argv[1:]
payload = {
    "schema_version": "coverage-regional-cram-v1",
    "sample_id": sample,
    "input_bam": input_bam,
    "reference_fasta": reference,
    "regions_bed": regions_bed,
    "source_coverage": float(source_coverage),
    "target_coverage": float(target_coverage),
    "achieved_coverage": float(achieved_coverage),
    "covered_bases": int(covered_bases),
    "source_depth_sum": int(source_depth_sum),
    "achieved_depth_sum": int(achieved_depth_sum),
    "sampling_fraction": float(fraction),
    "downsampling_seed": int(seed),
    "threads": int(threads),
    "output_format": "cram",
    "regional_only": True,
    "output_cram": output_cram,
    "output_index": output_index,
    "output_size_bytes": Path(output_cram).stat().st_size,
}
Path(metadata).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")' \
        "$metadata" "$sample" "$input_bam" "$reference" "$regions_bed" \
        "$source_coverage" "$coverage" "$achieved_coverage" "$covered_bases" \
        "$source_depth_sum" "$achieved_depth_sum" "$fraction" "$seed" \
        "$threads" "$output_cram" "$output_index"
      echo "[$(date -Is)] DONE ${sample} ${label} seed${seed}: ${achieved_coverage}x"
    done
  done
done

if [[ "$check_only" == true ]]; then
  echo "[$(date -Is)] Check-only completed; no CRAM was created."
else
  echo "[$(date -Is)] All selected GIAB regional CRAMs completed."
fi
