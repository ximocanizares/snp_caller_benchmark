#!/usr/bin/env bash
set -Eeuo pipefail

# Extrae las lecturas que solapan los 2.000 loci SSR, las ordena, escribe un
# CRAM por muestra y crea su indice CRAI. El proceso es secuencial y reanudable.

input_dir="${IBS_CRAM_DIR:-/media/ximo/1000genomes_IBS/1000genomes/bams/IBS}"
output_dir="${IBS_SSR_OUTPUT_DIR:-/media/ximo/1000genomes_IBS/1000genomes/SSR/muestras_test}"
bed="${IBS_SSR_BED:-${output_dir}/GRCh38_primary_autosomes_SSR_2000.seed42.bed}"
reference="${IBS_REFERENCE:-/media/ximo/1000genomes_IBS/1000genomes/genome/GRCh38_full_analysis_set_plus_decoy_hla.fa}"
threads="${IBS_SSR_THREADS:-4}"
sort_memory="${IBS_SSR_SORT_MEMORY:-1G}"
expected_samples="${IBS_EXPECTED_SAMPLES:-157}"

usage() {
  cat <<'EOF'
Uso:
  extract_ibs_ssr_crams.sh [--threads N] [--sort-memory TAMANO]
  extract_ibs_ssr_crams.sh [IBS_SSR_THREADS=N] [IBS_SSR_SORT_MEMORY=TAMANO]

Opciones:
  --threads N          Threads para samtools view, sort e index (por defecto: 4).
  --sort-memory TAMANO Memoria de sort por thread, por ejemplo 2G u 8G.
  -h, --help           Muestra esta ayuda.

Las variables de entorno siguen siendo validas como valores predeterminados,
pero los argumentos tienen prioridad.
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --threads)
      [[ $# -ge 2 ]] || { echo "Falta el valor de --threads" >&2; exit 2; }
      threads="$2"
      shift 2
      ;;
    --threads=*)
      threads="${1#*=}"
      shift
      ;;
    --sort-memory)
      [[ $# -ge 2 ]] || { echo "Falta el valor de --sort-memory" >&2; exit 2; }
      sort_memory="$2"
      shift 2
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
      echo "Argumento desconocido: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

mkdir -p "$output_dir"
log="${IBS_SSR_LOG:-${output_dir}/extract_ibs_ssr_crams.log}"
lock="${output_dir}/.extract_ibs_ssr_crams.lock"

exec > >(tee -a "$log") 2>&1
export PS4='+ [$(date -Is)] ${BASH_SOURCE##*/}:${LINENO}: '

exec 9>"$lock"
if ! flock -n 9; then
  echo "Ya hay otra ejecucion activa: $lock" >&2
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
  echo "[$(date -Is)] Fin con codigo ${status}. Log: ${log}"
  exit "$status"
}
trap cleanup EXIT INT TERM

for command in samtools find sort flock tee; do
  command -v "$command" >/dev/null || {
    echo "No se encuentra el comando requerido: $command" >&2
    exit 1
  }
done

[[ -d "$input_dir" ]] || {
  echo "No existe el directorio de entrada: $input_dir" >&2
  exit 1
}
[[ -s "$bed" ]] || {
  echo "No existe el BED o esta vacio: $bed" >&2
  exit 1
}
[[ -s "$reference" ]] || {
  echo "No existe la referencia: $reference" >&2
  exit 1
}
[[ -s "${reference}.fai" ]] || {
  echo "No existe el indice FASTA: ${reference}.fai" >&2
  exit 1
}
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || {
  echo "--threads debe ser un entero positivo: $threads" >&2
  exit 1
}
[[ "$sort_memory" =~ ^[1-9][0-9]*[KMG]?$ ]] || {
  echo "--sort-memory debe ser un entero con sufijo opcional K, M o G: $sort_memory" >&2
  exit 1
}
[[ "$expected_samples" =~ ^[1-9][0-9]*$ ]] || {
  echo "IBS_EXPECTED_SAMPLES debe ser un entero positivo: $expected_samples" >&2
  exit 1
}

bed_rows="$(awk 'NF && $1 !~ /^#/ {n++} END {print n+0}' "$bed")"
[[ "$bed_rows" -eq 2000 ]] || {
  echo "El BED debe contener 2.000 regiones; contiene: $bed_rows" >&2
  exit 1
}

mapfile -d '' inputs < <(
  find -L "$input_dir" -maxdepth 1 -type f -name '*.final.cram' -print0 \
    | sort -z
)

sample_count="${#inputs[@]}"
[[ "$sample_count" -gt 0 ]] || {
  echo "No se encontraron ficheros *.final.cram en $input_dir" >&2
  exit 1
}

echo "[$(date -Is)] Entrada: $input_dir"
echo "[$(date -Is)] BED: $bed (${bed_rows} regiones)"
echo "[$(date -Is)] Referencia: $reference"
echo "[$(date -Is)] Salida: $output_dir"
echo "[$(date -Is)] Muestras encontradas: $sample_count; esperadas: $expected_samples"
echo "[$(date -Is)] Threads: $threads; memoria de sort por thread: $sort_memory"

if [[ "$sample_count" -ne "$expected_samples" ]]; then
  echo "AVISO: se procesaran las ${sample_count} muestras presentes, no ${expected_samples}." >&2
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
    echo "Falta el indice de entrada: $input_index" >&2
    exit 1
  }

  if [[ -s "$output" && -s "$output_index" ]] \
    && samtools quickcheck -v "$output"; then
    echo "[$(date -Is)] ${sample}: salida valida existente; se omite"
    skipped=$((skipped + 1))
    current_tmp=""
    current_tmp_index=""
    continue
  fi

  echo "[$(date -Is)] ${sample}: extrayendo, ordenando y comprimiendo"
  rm -f -- "$current_tmp" "$current_tmp_index"

  # -M usa el indice y el iterador multirregion, evitando lecturas duplicadas
  # cuando una alineacion solapa mas de un intervalo del BED.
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

  echo "[$(date -Is)] ${sample}: terminado: $output"
done

echo "[$(date -Is)] Proceso completo: creadas=${completed}, omitidas=${skipped}, total=${sample_count}"
