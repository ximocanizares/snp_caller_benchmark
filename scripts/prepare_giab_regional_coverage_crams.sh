#!/usr/bin/env bash
set -Eeuo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# Runs where it is called from -- a study's root -- and takes every input from
# that study's machine configuration. It used to `cd` here first and name one
# study's reference, alignments, BEDs and output directory as literal paths,
# with that study's three samples as the default, so since the repositories
# split it worked on the toolkit's tree, which holds none of them.
#
# The snp_pipeline that reads the configuration is this toolkit's, whatever
# the working directory's environment imports. Same reasoning as
# container.sh's own_python.
export PYTHONPATH="${project_root}/src${PYTHONPATH:+:${PYTHONPATH}}"
python_command=(uv run --frozen python)

dataset=""
output_root=""
regions_field="confident_bed"
threads="${GIAB_COVERAGE_THREADS:-2}"
force=false
check_only=false

usage() {
  cat <<'EOF'
Usage: prepare_giab_regional_coverage_crams.sh --dataset NAME --output-dir DIR
         --coverage X [--coverage X ...] --seed N [--seed N ...] [options]

Generate deterministic CRAMs restricted to each sample's regions: only the
reads inside the regions BED are kept (`samtools view -L`), downsampled to the
target mean coverage measured over that BED. Run it from the study root; every
input comes from the machine configuration's dataset:

  reference      datasets.NAME.reference -> references.<name>.fasta (and .fai)
  alignment      datasets.NAME.samples.<ID>.source_alignment
  regions        datasets.NAME.samples.<ID>.<regions field> (confident_bed)

Outputs are <DIR>/<ID>/<ID>.<label>.seed<N>.regions.cram, with its .crai and a
.regions.coverage.json record. This is not what snp_pipeline.coverage writes:
that module downsamples the whole alignment and uses the BED only to measure
coverage.

Options:
  --dataset NAME         Machine-configuration dataset (required)
  --output-dir DIR       Where the CRAMs go (required)
  --coverage X           Target coverage; repeatable (at least one)
  --seed N               Downsampling seed; repeatable (at least one)
  --sample-id ID         Select one of the dataset's samples; repeatable
                         (default: every sample the dataset declares)
  --regions-field KEY    The sample field naming the regions BED
                         (default: confident_bed)
  --config PATH          Machine configuration (default:
                         config/machine.local.yaml, or SNP_PIPELINE_CONFIG)
  --threads N            Threads for each samtools command (default: 2)
  --force                Replace complete or partial selected outputs
  --check-only           Validate inputs and print the execution plan
  -h, --help             Show this help

The log is <DIR>/prepare_giab_regional_coverage_crams.log, or under
GIAB_COVERAGE_LOG_DIR. samtools must be on PATH: run it in the development
container from the study root, for example

  podman exec snp-pipeline-dev bash -lc \
    'cd /workspace && ../snp_caller_benchmark/scripts/prepare_giab_regional_coverage_crams.sh ...'
EOF
}

selected_samples=()
coverages=()
seeds=()
need_value() {
  [[ $# -ge 2 ]] || {
    echo "$1 needs a value." >&2
    exit 2
  }
}
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dataset)
      need_value "$@"
      dataset="$2"
      shift 2
      ;;
    --output-dir)
      need_value "$@"
      output_root="$2"
      shift 2
      ;;
    --sample-id)
      need_value "$@"
      selected_samples+=("$2")
      shift 2
      ;;
    --coverage)
      need_value "$@"
      coverages+=("$2")
      shift 2
      ;;
    --seed)
      need_value "$@"
      seeds+=("$2")
      shift 2
      ;;
    --regions-field)
      need_value "$@"
      regions_field="$2"
      shift 2
      ;;
    --config)
      need_value "$@"
      export SNP_PIPELINE_CONFIG="$2"
      shift 2
      ;;
    --threads)
      need_value "$@"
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

[[ -n "$dataset" ]] || { echo "--dataset is required." >&2; exit 2; }
[[ -n "$output_root" ]] || { echo "--output-dir is required." >&2; exit 2; }
[[ ${#coverages[@]} -gt 0 ]] || { echo "Give at least one --coverage." >&2; exit 2; }
[[ ${#seeds[@]} -gt 0 ]] || { echo "Give at least one --seed." >&2; exit 2; }
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || {
  echo "--threads must be a positive integer." >&2
  exit 2
}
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

# Every input, from the machine configuration: the reference and its index,
# then one line per selected sample with its alignment and regions BED. A
# sample the dataset does not declare, or one without the field, is refused
# there, by the configuration's own error.
resolved="$("${python_command[@]}" -c '
import sys

from snp_pipeline.errors import PipelineError
from snp_pipeline.project_config import load_machine_config

dataset_name, field, *selected = sys.argv[1:]
try:
    machine = load_machine_config()
    dataset = machine.dataset(dataset_name)
    reference = machine.reference(dataset.reference)
    samples = selected or list(dataset.samples)
    rows = [("reference", str(reference.fasta), str(reference.fai))]
    for sample_id in samples:
        fields = dataset.sample(sample_id)
        missing = [key for key in ("source_alignment", field) if key not in fields]
        if missing:
            names = " and ".join(missing)
            print(
                f"ERROR [MACHINE_CONFIG_SAMPLE_FIELD_MISSING] datasets.{dataset_name}."
                f"samples.{sample_id} has no {names}.",
                file=sys.stderr,
            )
            raise SystemExit(2)
        rows.append(("sample", sample_id, str(fields["source_alignment"]), str(fields[field])))
except PipelineError as error:
    print(f"ERROR [{error.code}] {error}", file=sys.stderr)
    raise SystemExit(error.exit_code)
for row in rows:
    if any(any(c in value for c in "\t\n") for value in row):
        print(f"ERROR a configured path holds a tab or a newline: {row!r}", file=sys.stderr)
        raise SystemExit(2)
    print("\t".join(row))
' "$dataset" "$regions_field" "${selected_samples[@]}")"

reference=""
reference_index=""
samples=()
declare -A input_alignment=()
declare -A regions_bed_of=()
while IFS=$'\t' read -r kind first second third; do
  case "$kind" in
    reference)
      reference="$first"
      reference_index="$second"
      ;;
    sample)
      samples+=("$first")
      input_alignment["$first"]="$second"
      regions_bed_of["$first"]="$third"
      ;;
  esac
done <<<"$resolved"
[[ ${#samples[@]} -gt 0 ]] || {
  echo "Dataset ${dataset} declares no sample." >&2
  exit 2
}

log_dir="${GIAB_COVERAGE_LOG_DIR:-${output_root}}"
log_path="${log_dir}/prepare_giab_regional_coverage_crams.log"
lock_path="${output_root}/.prepare_giab_regional_coverage_crams.lock"

mkdir -p "$log_dir" "$output_root"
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

command -v samtools >/dev/null || {
  echo "Required command is unavailable: samtools" >&2
  exit 1
}
for path in "$reference" "$reference_index"; do
  [[ -s "$path" ]] || {
    echo "Missing or empty reference input: $path" >&2
    exit 1
  }
done

echo "[$(date -Is)] Dataset: ${dataset}; samples: ${samples[*]}"
echo "[$(date -Is)] Coverages: ${coverages[*]}x; seeds: ${seeds[*]}"
echo "[$(date -Is)] Threads: ${threads}; output: ${output_root}"
df -h "$output_root" | tail -n 1

for sample in "${samples[@]}"; do
  input_bam="${input_alignment[$sample]}"
  regions_bed="${regions_bed_of[$sample]}"
  input_index=""
  for candidate in "${input_bam}.bai" "${input_bam}.crai" "${input_bam%.*}.bai" "${input_bam%.*}.crai"; do
    if [[ -s "$candidate" ]]; then
      input_index="$candidate"
      break
    fi
  done
  for path in "$input_bam" "$regions_bed"; do
    [[ -s "$path" ]] || {
      echo "Missing or empty input for ${sample}: $path" >&2
      exit 1
    }
  done
  [[ -n "$input_index" ]] || {
    echo "Missing index for ${sample}'s alignment: $input_bam" >&2
    exit 1
  }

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
        "${python_command[@]}" -c 'import sys
source = float(sys.argv[1])
target = float(sys.argv[2])
if not 0 < target <= source:
    raise SystemExit(f"target {target:g}x is incompatible with source {source:.3f}x")
print(f"{target / source:.12f}")' "$source_coverage" "$coverage"
      )"
      sampling_arg="$(
        "${python_command[@]}" -c 'import sys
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
      "${python_command[@]}" -c 'import json, sys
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
