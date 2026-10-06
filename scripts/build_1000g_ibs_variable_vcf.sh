#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  build_1000g_ibs_variable_vcf.sh --source-vcf VCF --population-table TABLE
                                  --population CODE [--out-dir DIR]
                                  [--output-vcf VCF] [--threads N]

Subset a 1000 Genomes callset to one population's samples and keep the sites
still polymorphic among them.

Required (there is no default):
  --source-vcf VCF          The callset to subset, e.g.
                            ALL.wgs.mergedSV.v8.20130502.svs.genotypes.GRCh38.vcf.gz.
  --population-table TABLE  The population metadata, with SampleID and
                            Population columns (20130606_g1k_3202_samples_ped_population.txt).
  --population CODE         The population to keep, as the table spells it (e.g. IBS).

Options:
  --out-dir DIR             Where the outputs go (default: data/1000_genomes_snv in the
                            workspace: SNP_PIPELINE_WORKSPACE_ROOT, else the working
                            directory).
  --output-vcf VCF          The output VCF (default: <out-dir>/<CODE>.<source name
                            without ALL. and .vcf.gz>.variable.vcf.gz).
  --threads N               bcftools threads (default: 4).
  -h, --help                Show this help.

SOURCE_VCF, POPULATION_TABLE, POPULATION, OUT_DIR, OUTPUT_VCF and THREADS are
read when the matching option is not given.
EOF
}

# The default output (data/...) is the workspace's: the study that runs this,
# named by SNP_PIPELINE_WORKSPACE_ROOT or, without it, the working directory.
# It used to resolve against the directory this script sits in, which since the
# repositories split is the toolkit's tree. The inputs, and the population,
# used to default to one study's layout (source/1000_genemes/...) and one
# study's population (IBS); they have no default now.
workspace_root="${SNP_PIPELINE_WORKSPACE_ROOT:-$PWD}"
if [[ ! -d "${workspace_root}" ]]; then
  echo "SNP_PIPELINE_WORKSPACE_ROOT is not a directory: ${workspace_root}" >&2
  exit 1
fi
workspace_root="$(cd "${workspace_root}" && pwd)"

source_vcf="${SOURCE_VCF:-}"
population_table="${POPULATION_TABLE:-}"
population="${POPULATION:-}"
out_dir="${OUT_DIR:-}"
output_vcf="${OUTPUT_VCF:-}"
threads="${THREADS:-4}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --source-vcf | --population-table | --population | --out-dir | --output-vcf | --threads)
      if [[ $# -lt 2 ]]; then
        echo "$1 needs a value." >&2
        exit 2
      fi
      case "$1" in
        --source-vcf) source_vcf="$2" ;;
        --population-table) population_table="$2" ;;
        --population) population="$2" ;;
        --out-dir) out_dir="$2" ;;
        --output-vcf) output_vcf="$2" ;;
        --threads) threads="$2" ;;
      esac
      shift 2
      ;;
    -h | --help)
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

missing=()
[[ -n "${source_vcf}" ]] || missing+=("--source-vcf is required: the callset to subset.")
[[ -n "${population_table}" ]] \
  || missing+=("--population-table is required: the 1000 Genomes population metadata.")
[[ -n "${population}" ]] || missing+=("--population is required: the population to keep.")
if [[ ${#missing[@]} -gt 0 ]]; then
  printf 'ERROR %s\n' "${missing[@]}" >&2
  echo "There is no default. See --help." >&2
  exit 2
fi

out_dir="${out_dir:-${workspace_root}/data/1000_genomes_snv}"
source_name="${source_vcf##*/}"
source_name="${source_name#ALL.}"
source_name="${source_name%.vcf.gz}"
output_vcf="${output_vcf:-${out_dir}/${population}.${source_name}.variable.vcf.gz}"

population_samples="${out_dir}/${population}.samples.population.txt"
selected_samples="${out_dir}/${population}.samples.txt"
missing_samples="${out_dir}/${population}.samples.missing_from_vcf.txt"
readme_path="${out_dir}/README.md"

for tool in bcftools awk sort wc; do
  if ! command -v "${tool}" >/dev/null 2>&1; then
    echo "Missing required tool: ${tool}" >&2
    exit 1
  fi
done

if [[ ! -s "${source_vcf}" ]]; then
  echo "Input VCF not found or empty: ${source_vcf}" >&2
  exit 1
fi
if [[ ! -s "${population_table}" ]]; then
  echo "Population table not found or empty: ${population_table}" >&2
  exit 1
fi

mkdir -p "${out_dir}"

awk -v population="${population}" '
  NR == 1 {
    for (i = 1; i <= NF; i++) {
      if ($i == "SampleID") {
        sample_col = i
      }
      if ($i == "Population") {
        population_col = i
      }
    }
    if (!sample_col || !population_col) {
      print "Population table must contain SampleID and Population columns" > "/dev/stderr"
      exit 2
    }
    next
  }
  $population_col == population {
    print $sample_col
  }
' "${population_table}" > "${population_samples}"

population_sample_count="$(wc -l < "${population_samples}")"
if [[ "${population_sample_count}" -eq 0 ]]; then
  echo "No samples found for population ${population} in ${population_table}" >&2
  exit 1
fi

tmp_dir="$(mktemp -d)"
trap 'rm -rf "${tmp_dir}"' EXIT
vcf_samples="${tmp_dir}/vcf.samples.txt"
bcftools query -l "${source_vcf}" > "${vcf_samples}"

awk 'NR == FNR { present[$1] = 1; next } present[$1] { print $1 }' \
  "${vcf_samples}" \
  "${population_samples}" > "${selected_samples}"
awk 'NR == FNR { present[$1] = 1; next } !present[$1] { print $1 }' \
  "${vcf_samples}" \
  "${population_samples}" > "${missing_samples}"

selected_sample_count="$(wc -l < "${selected_samples}")"
missing_sample_count="$(wc -l < "${missing_samples}")"
if [[ "${selected_sample_count}" -eq 0 ]]; then
  echo "No ${population} samples from ${population_table} are present in ${source_vcf}" >&2
  exit 1
fi

bcftools view \
  --samples-file "${selected_samples}" \
  --threads "${threads}" \
  --output-type u \
  "${source_vcf}" \
  | bcftools view \
      --trim-alt-alleles \
      --min-ac 1:minor \
      --threads "${threads}" \
      --output-type z \
      --output "${output_vcf}"

bcftools index --tbi --force "${output_vcf}"

variant_count="$(bcftools view --no-header "${output_vcf}" | wc -l)"
created_at="$(date -u +"%Y-%m-%dT%H:%M:%SZ")"
bcftools_version="$(bcftools --version | head -n 1)"

cat > "${readme_path}" <<EOF
# 1000 Genomes ${population} variable variants

Generated on ${created_at}.

This directory contains a VCF restricted to samples annotated as population
\`${population}\` in the 1000 Genomes population metadata, retaining only sites
that remain polymorphic after subsetting to those samples.

## Inputs

- Source VCF:
  \`${source_vcf}\`
- Population table:
  \`${population_table}\`

## Outputs

- Filtered VCF:
  \`${output_vcf}\`
- Tabix index:
  \`${output_vcf}.tbi\`
- Samples annotated as ${population} in the population table:
  \`${population_samples}\`
- Samples used in the VCF subset:
  \`${selected_samples}\`
- Samples annotated as ${population} but absent from the source VCF:
  \`${missing_samples}\`

## Selection

1. Extracted samples with \`Population == "${population}"\` from the population
   table.
2. Intersected those samples with the sample IDs present in the source VCF.
3. Subset the VCF to the intersecting ${population} samples.
4. Recalculated allele counts during subsetting with \`bcftools view\`.
5. Retained only polymorphic sites in the subset with
   \`bcftools view --min-ac 1:minor\`.
6. Trimmed alternate alleles not observed in the subset with
   \`bcftools view --trim-alt-alleles\`.
7. Compressed the result as VCF.gz and indexed it with tabix.

## Counts

- ${population} samples in population table: ${population_sample_count}
- ${population} samples present in source VCF and used: ${selected_sample_count}
- ${population} samples absent from source VCF: ${missing_sample_count}
- Variable records retained: ${variant_count}

## Tooling

- ${bcftools_version}
- Script: \`scripts/build_1000g_ibs_variable_vcf.sh\`
EOF

echo "Wrote ${output_vcf}"
echo "Wrote ${output_vcf}.tbi"
echo "Wrote ${readme_path}"
