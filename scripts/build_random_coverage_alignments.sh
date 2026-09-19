#!/usr/bin/env bash
set -Eeuo pipefail

MIN_COVERAGE=5
MAX_COVERAGE=20
RANDOM_SEED=42
THREADS=8
OUTPUT_FORMAT=cram
FORCE=false

usage() {
  cat <<'EOF'
Usage:
  build_random_coverage_alignments.sh --input-dir DIR --output-dir DIR \
    --reference-fasta FILE [options]

Creates one coordinate-sorted and indexed alignment per input BAM/CRAM. Each
sample receives a reproducible random integer target coverage from 5x to 20x.

Required:
  --input-dir DIR          Directory containing BAM and/or CRAM files.
  --output-dir DIR         Directory for generated files.
  --reference-fasta FILE   Reference FASTA (a FILE.fai index is required).

Options:
  --min-coverage N         Minimum target coverage (default: 5).
  --max-coverage N         Maximum target coverage (default: 20).
  --random-seed N          Seed for coverage selection (default: 42).
  --threads N              samtools threads (default: 8).
  --output-format FORMAT   cram or bam (default: cram).
  --force                  Replace existing output files.
  -h, --help               Show this help.
EOF
}

input_dir=
output_dir=
reference=
while (($#)); do
  case "$1" in
    --input-dir) input_dir="${2:-}"; shift 2 ;;
    --output-dir) output_dir="${2:-}"; shift 2 ;;
    --reference-fasta) reference="${2:-}"; shift 2 ;;
    --min-coverage) MIN_COVERAGE="${2:-}"; shift 2 ;;
    --max-coverage) MAX_COVERAGE="${2:-}"; shift 2 ;;
    --random-seed) RANDOM_SEED="${2:-}"; shift 2 ;;
    --threads) THREADS="${2:-}"; shift 2 ;;
    --output-format) OUTPUT_FORMAT="${2:-}"; shift 2 ;;
    --force) FORCE=true; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage >&2; exit 2 ;;
  esac
done

for command in samtools awk find sort; do
  command -v "$command" >/dev/null || {
    echo "Required command not found: $command" >&2
    exit 1
  }
done
[[ -d "$input_dir" ]] || { echo "Input directory does not exist: $input_dir" >&2; exit 1; }
[[ -n "$output_dir" ]] || { echo "--output-dir is required" >&2; exit 2; }
[[ -s "$reference" ]] || { echo "Reference FASTA is missing or empty: $reference" >&2; exit 1; }
[[ -s "${reference}.fai" ]] || { echo "Reference index is missing: ${reference}.fai" >&2; exit 1; }
[[ "$MIN_COVERAGE" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid --min-coverage" >&2; exit 2; }
[[ "$MAX_COVERAGE" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid --max-coverage" >&2; exit 2; }
((MAX_COVERAGE >= MIN_COVERAGE)) || { echo "Maximum coverage is below minimum" >&2; exit 2; }
[[ "$RANDOM_SEED" =~ ^[0-9]+$ ]] || { echo "Invalid --random-seed" >&2; exit 2; }
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid --threads" >&2; exit 2; }
[[ "$OUTPUT_FORMAT" == cram || "$OUTPUT_FORMAT" == bam ]] || {
  echo "--output-format must be cram or bam" >&2; exit 2;
}

mkdir -p "$output_dir"
regions="${output_dir}/.reference_regions.$$.bed"
trap 'rm -f -- "$regions"' EXIT
awk 'BEGIN {OFS="\t"} {print $1, 0, $2}' "${reference}.fai" > "$regions"

mapfile -d '' inputs < <(
  find -L "$input_dir" -maxdepth 1 -type f \( -iname '*.bam' -o -iname '*.cram' \) -print0 |
    sort -z
)
(("${#inputs[@]}" > 0)) || { echo "No BAM or CRAM files found in: $input_dir" >&2; exit 1; }

# Bash RANDOM is deterministic after assignment and sufficient for selecting
# integer targets; samtools receives a separate deterministic seed per sample.
RANDOM=$((RANDOM_SEED % 32768))
manifest="${output_dir}/random_coverage_manifest.tsv"
if [[ -e "$manifest" && "$FORCE" != true ]]; then
  echo "Output already exists: $manifest (use --force to replace)" >&2
  exit 1
fi
printf 'sample_id\tinput_alignment\ttarget_coverage\tsource_coverage\tachieved_coverage\tsampling_fraction\tdownsampling_seed\toutput_alignment\toutput_index\n' > "$manifest"

for input in "${inputs[@]}"; do
  filename="${input##*/}"
  sample="${filename%.*}"
  target=$((MIN_COVERAGE + RANDOM % (MAX_COVERAGE - MIN_COVERAGE + 1)))
  downsampling_seed=$((1 + RANDOM + RANDOM * 32768))
  output="${output_dir}/${sample}.${target}x.seed${RANDOM_SEED}.${OUTPUT_FORMAT}"
  [[ "$OUTPUT_FORMAT" == cram ]] && index="${output}.crai" || index="${output}.bai"

  if [[ ("$FORCE" != true) && (-e "$output" || -e "$index") ]]; then
    echo "Output already exists for $sample (use --force to replace)" >&2
    exit 1
  fi
  rm -f -- "$output" "$index"

  source_coverage="$(samtools bedcov --reference "$reference" "$regions" "$input" |
    awk '{bases += $3-$2; depth += $NF} END {if (!bases) exit 1; printf "%.12f", depth/bases}')"
  fraction="$(awk -v source="$source_coverage" -v target="$target" 'BEGIN {
    if (source <= 0 || target > source) exit 1
    printf "%.12f", target/source
  }')" || {
    echo "$sample: target ${target}x exceeds source coverage ${source_coverage}x" >&2
    exit 1
  }
  sampling_argument="${downsampling_seed}.${fraction#0.}"
  output_type=BAM
  [[ "$OUTPUT_FORMAT" == cram ]] && output_type=CRAM

  echo "$sample: creating sorted ${target}x $OUTPUT_FORMAT"
  samtools view -@ "$THREADS" -T "$reference" -h -s "$sampling_argument" "$input" |
    samtools sort -@ "$THREADS" --reference "$reference" -O "$output_type" -o "$output" -
  samtools quickcheck -v "$output"
  samtools index -@ "$THREADS" "$output" "$index"

  achieved_coverage="$(samtools bedcov --reference "$reference" "$regions" "$output" |
    awk '{bases += $3-$2; depth += $NF} END {if (!bases) exit 1; printf "%.12f", depth/bases}')"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$sample" "$input" "$target" "$source_coverage" "$achieved_coverage" \
    "$fraction" "$downsampling_seed" "$output" "$index" >> "$manifest"
done

echo "Completed ${#inputs[@]} samples. Manifest: $manifest"
