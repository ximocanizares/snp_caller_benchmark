#!/usr/bin/env bash
set -euo pipefail

# Usage:
#   scripts/build_subsample_cram.sh <input_cram> <reference_fasta> <target_reads> <output_cram>

if [[ $# -ne 4 ]]; then
  echo "Usage: $0 <input_cram> <reference_fasta> <target_reads> <output_cram>"
  exit 1
fi

input_cram="$1"
reference_fasta="$2"
target_reads="$3"
output_cram="$4"

output_dir="$(dirname "$output_cram")"
output_prefix="${output_cram%.cram}"
header_tmp="$(mktemp)"
reheadered_cram="${output_cram}.reheadered"
mkdir -p "$output_dir"
trap 'rm -f "$header_tmp" "$reheadered_cram"' EXIT

total_reads="$(samtools view -T "$reference_fasta" -c "$input_cram")"

fraction="$(awk -v total="$total_reads" -v target="$target_reads" 'BEGIN { f = target / total; if (f > 1.0) f = 1.0; printf "%.8f", f }')"

if [[ "$fraction" == "1.00000000" ]]; then
  samtools view -@ 8 -T "$reference_fasta" -h "$input_cram" \
    | samtools view -@ 8 -C -T "$reference_fasta" -o "$output_cram" -
else
  samtools view -@ 8 -T "$reference_fasta" -h -s "42.${fraction#0.}" "$input_cram" \
    | samtools view -@ 8 -C -T "$reference_fasta" -o "$output_cram" -
fi

samtools view -H "$output_cram" \
  | awk '
      BEGIN { FS = OFS = "\t" }
      /^@RG/ {
        delete seen
        line = $1
        for (i = 2; i <= NF; i++) {
          tag = substr($i, 1, 2)
          if (!(tag in seen)) {
            seen[tag] = 1
            line = line OFS $i
          }
        }
        print line
        next
      }
      { print }
    ' > "$header_tmp"
samtools reheader "$header_tmp" "$output_cram" > "$reheadered_cram"
mv "$reheadered_cram" "$output_cram"
samtools index -@ 8 "$output_cram"
samtools view -T "$reference_fasta" -c "$output_cram" > "${output_prefix}.count.txt"
samtools stats -r "$reference_fasta" "$output_cram" > "${output_prefix}.stats"

echo "TOTAL_INPUT=$total_reads"
echo "FRACTION_USED=$fraction"
echo "TOTAL_OUTPUT=$(cat "${output_prefix}.count.txt")"
ls -lh "$output_cram" "$output_cram.crai" "${output_prefix}.stats"
