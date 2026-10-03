#!/usr/bin/env bash
set -Eeuo pipefail

# Extracts the reads overlapping the 2,000 SSR loci from each IBS CRAM, sorts
# them, and writes one CRAM per sample with its CRAI index. Sequential and
# resumable: a sample whose output is already valid is skipped.

# The input CRAMs, the output directory and the reference used to default to
# one machine's data disk, each overridable by one of these variables. On any
# other machine the defaults named nothing, or somewhere nobody chose. They are
# required arguments now, and a variable still set is refused rather than
# silently ignored.
retired_variables=(
  "IBS_CRAM_DIR:--input-dir"
  "IBS_SSR_OUTPUT_DIR:--output-dir"
  "IBS_REFERENCE:--reference"
)

input_dir=""
output_dir=""
reference=""
threads="${IBS_SSR_THREADS:-4}"
sort_memory="${IBS_SSR_SORT_MEMORY:-1G}"
expected_samples="${IBS_EXPECTED_SAMPLES:-157}"

usage() {
  cat <<'EOF'
Usage:
  extract_ibs_ssr_crams.sh --input-dir DIR --output-dir DIR --reference FASTA
                           [--threads N] [--sort-memory SIZE]

Required (there is no default location):
  --input-dir DIR      Directory of the indexed *.final.cram files to extract from.
  --output-dir DIR     Directory the per-sample SSR CRAMs, the log and the lock
                       are written to. Created if absent.
  --reference FASTA    The FASTA the input CRAMs were encoded against, with its
                       .fai beside it. The outputs are encoded against it too.

Options:
  --threads N          Threads for samtools view, sort and index (default: 4).
  --sort-memory SIZE   Sort memory per thread, for example 2G or 8G (default: 1G).
  -h, --help           Show this help.

Environment:
  IBS_SSR_BED          The 2,000-locus BED (default:
                       <output-dir>/GRCh38_primary_autosomes_SSR_2000.seed42.bed).
  IBS_SSR_LOG          The log file (default: <output-dir>/extract_ibs_ssr_crams.log).
  IBS_SSR_THREADS, IBS_SSR_SORT_MEMORY
                       Defaults for --threads and --sort-memory; the arguments
                       take precedence. IBS_SSR_THREADS=N and
                       IBS_SSR_SORT_MEMORY=SIZE are also accepted as arguments.
  IBS_EXPECTED_SAMPLES The sample count to expect (default: 157); a different
                       count is reported, not refused.
EOF
}

refuse() { printf 'ERROR %s\n' "$*" >&2; exit 2; }

while [[ $# -gt 0 ]]; do
  case "$1" in
    --input-dir | --output-dir | --reference | --threads | --sort-memory)
      [[ $# -ge 2 ]] || refuse "$1 needs a value."
      case "$1" in
        --input-dir) input_dir="$2" ;;
        --output-dir) output_dir="$2" ;;
        --reference) reference="$2" ;;
        --threads) threads="$2" ;;
        --sort-memory) sort_memory="$2" ;;
      esac
      shift 2
      ;;
    --input-dir=*)
      input_dir="${1#*=}"
      shift
      ;;
    --output-dir=*)
      output_dir="${1#*=}"
      shift
      ;;
    --reference=*)
      reference="${1#*=}"
      shift
      ;;
    --threads=*)
      threads="${1#*=}"
      shift
      ;;
    --sort-memory=*)
      sort_memory="${1#*=}"
      shift
      ;;
    IBS_SSR_THREADS=*)
      threads="${1#*=}"
      shift
      ;;
    IBS_SSR_SORT_MEMORY=*)
      sort_memory="${1#*=}"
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

for entry in "${retired_variables[@]}"; do
  variable="${entry%%:*}"
  option="${entry#*:}"
  if [[ -n "${!variable+set}" ]]; then
    refuse "${variable} is no longer read. Pass ${option} instead, and unset ${variable}."
  fi
done

missing=()
[[ -n "$input_dir" ]] \
  || missing+=("--input-dir is required: the directory of the indexed *.final.cram files.")
[[ -n "$output_dir" ]] \
  || missing+=("--output-dir is required: the directory the SSR CRAMs are written to.")
[[ -n "$reference" ]] \
  || missing+=("--reference is required: the FASTA the input CRAMs were encoded against.")
if [[ ${#missing[@]} -gt 0 ]]; then
  printf 'ERROR %s\n' "${missing[@]}" >&2
  echo "There is no default location. See --help." >&2
  exit 2
fi

bed="${IBS_SSR_BED:-${output_dir}/GRCh38_primary_autosomes_SSR_2000.seed42.bed}"

mkdir -p "$output_dir"
log="${IBS_SSR_LOG:-${output_dir}/extract_ibs_ssr_crams.log}"
lock="${output_dir}/.extract_ibs_ssr_crams.lock"

exec > >(tee -a "$log") 2>&1
export PS4='+ [$(date -Is)] ${BASH_SOURCE##*/}:${LINENO}: '

exec 9>"$lock"
if ! flock -n 9; then
  echo "Another run is already active: $lock" >&2
  exit 1
fi

current_tmp=""
current_tmp_index=""
cleanup() {
  status=$?
  trap - EXIT INT TERM
  if [[ -n "$current_tmp" ]]; then
    rm -f -- "$current_tmp" "$current_tmp_index"
  fi
  echo "[$(date -Is)] Finished with status ${status}. Log: ${log}"
  exit "$status"
}
trap cleanup EXIT INT TERM

for command in samtools find sort flock tee; do
  command -v "$command" >/dev/null || {
    echo "Required command not found: $command" >&2
    exit 1
  }
done

[[ -d "$input_dir" ]] || {
  echo "Input directory does not exist: $input_dir" >&2
  exit 1
}
[[ -s "$bed" ]] || {
  echo "BED is missing or empty: $bed" >&2
  exit 1
}
[[ -s "$reference" ]] || {
  echo "Reference does not exist: $reference" >&2
  exit 1
}
[[ -s "${reference}.fai" ]] || {
  echo "FASTA index does not exist: ${reference}.fai" >&2
  exit 1
}
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || {
  echo "--threads must be a positive integer: $threads" >&2
  exit 1
}
[[ "$sort_memory" =~ ^[1-9][0-9]*[KMG]?$ ]] || {
  echo "--sort-memory must be an integer with an optional K, M or G suffix: $sort_memory" >&2
  exit 1
}
[[ "$expected_samples" =~ ^[1-9][0-9]*$ ]] || {
  echo "IBS_EXPECTED_SAMPLES must be a positive integer: $expected_samples" >&2
  exit 1
}

bed_rows="$(awk 'NF && $1 !~ /^#/ {n++} END {print n+0}' "$bed")"
[[ "$bed_rows" -eq 2000 ]] || {
  echo "The BED must hold 2,000 regions; it holds: $bed_rows" >&2
  exit 1
}

mapfile -d '' inputs < <(
  find -L "$input_dir" -maxdepth 1 -type f -name '*.final.cram' -print0 \
    | sort -z
)

sample_count="${#inputs[@]}"
[[ "$sample_count" -gt 0 ]] || {
  echo "No *.final.cram files found in $input_dir" >&2
  exit 1
}

echo "[$(date -Is)] Input: $input_dir"
echo "[$(date -Is)] BED: $bed (${bed_rows} regions)"
echo "[$(date -Is)] Reference: $reference"
echo "[$(date -Is)] Output: $output_dir"
echo "[$(date -Is)] Samples found: $sample_count; expected: $expected_samples"
echo "[$(date -Is)] Threads: $threads; sort memory per thread: $sort_memory"

if [[ "$sample_count" -ne "$expected_samples" ]]; then
  echo "WARNING: processing the ${sample_count} samples present, not ${expected_samples}." >&2
fi

completed=0
skipped=0

for input in "${inputs[@]}"; do
  filename="${input##*/}"
  sample="${filename%.final.cram}"
  input_index="${input}.crai"
  output="${output_dir}/${sample}.SSR_2000.seed42.sorted.cram"
  output_index="${output}.crai"
  current_tmp="${output}.tmp"
  current_tmp_index="${current_tmp}.crai"
  sort_prefix="${output_dir}/.${sample}.SSR_2000.sort"

  [[ -s "$input_index" ]] || {
    echo "Input index is missing: $input_index" >&2
    exit 1
  }

  if [[ -s "$output" && -s "$output_index" ]] \
    && samtools quickcheck -v "$output"; then
    echo "[$(date -Is)] ${sample}: valid output exists; skipped"
    skipped=$((skipped + 1))
    current_tmp=""
    current_tmp_index=""
    continue
  fi

  echo "[$(date -Is)] ${sample}: extracting, sorting and compressing"
  rm -f -- "$current_tmp" "$current_tmp_index"

  # -M uses the index and the multi-region iterator, so a read overlapping more
  # than one BED interval is written once.
  samtools view \
    -@ "$threads" \
    -T "$reference" \
    -M \
    -L "$bed" \
    -u \
    "$input" \
    | samtools sort \
        -@ "$threads" \
        -m "$sort_memory" \
        -T "$sort_prefix" \
        -O CRAM \
        --reference "$reference" \
        -o "$current_tmp" \
        -

  samtools quickcheck -v "$current_tmp"
  samtools index -@ "$threads" "$current_tmp" "$current_tmp_index"

  mv -f -- "$current_tmp" "$output"
  mv -f -- "$current_tmp_index" "$output_index"
  current_tmp=""
  current_tmp_index=""
  completed=$((completed + 1))

  echo "[$(date -Is)] ${sample}: done: $output"
done

echo "[$(date -Is)] Complete: created=${completed}, skipped=${skipped}, total=${sample_count}"
