#!/usr/bin/env bash
# Regenerate the hap.py fixture that tests/test_happy_records.py counts.
#
# Usage: make_fixture.sh [OUTPUT_DIR]
#
# Runs the real hap.py image, docker.io/jmcdani20/hap.py:v0.3.12 (vcfeval
# engine), through rootless `podman run --rm`, twice on the synthetic inputs
# kept beside this script:
#
#   ref.fa, ref.fa.fai   two contigs, ctgA (3,000 bases) and ctgB (2,000)
#   truth.vcf            the truth (plain text; bgzipped and indexed here)
#   query.vcf            the query (plain text; bgzipped and indexed here)
#   run.confident.bed    hap.py's -f regions
#   strata.tsv           the stratification of the second run: stratum names
#                        and their BEDs (strata/*.bed) as the container sees
#                        them, under /fixture
#
# and copies into OUTPUT_DIR (default: this script's directory) only what the
# tests read:
#
#   run.vcf.gz, run.vcf.gz.tbi, run.summary.csv
#       hap.py truth.vcf.gz query.vcf.gz -f run.confident.bed -r ref.fa
#       --engine=vcfeval --engine-vcfeval-template ref.sdf --threads=1
#   stratified.vcf.gz, stratified.vcf.gz.tbi, stratified.summary.csv,
#   stratified.extended.csv
#       the same, with --stratification strata.tsv
#
# Everything else -- the bgzipped inputs, the RTG SDF of the reference
# (`rtg format`, from the same image), hap.py's other outputs -- lives in a
# temporary directory under $TMPDIR (or /tmp) that is removed on exit.
#
# Deterministic: the counts, the records and their order. Not deterministic:
# the VCF header lines ##fileDate (the day of the run) and ##CL (vcfeval's
# command line, with hap.py's random temporary file names), and so the bytes
# of the .vcf.gz and its .tbi. The tests must not depend on those lines.
set -euo pipefail

IMAGE="docker.io/jmcdani20/hap.py:v0.3.12"
HAPPY="/opt/hap.py/bin/hap.py"
RTG="/opt/hap.py/libexec/rtg-tools-install/rtg"
BGZIP="/opt/hap.py/bin/bgzip"
TABIX="/opt/hap.py/bin/tabix"
# Where the working directory is mounted in the container; strata.tsv names
# its BEDs under it.
MOUNT="/fixture"

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
output="${1:-$here}"
if [[ ! -d "$output" ]]; then
    echo "make_fixture.sh: output directory $output does not exist" >&2
    exit 2
fi
output="$(cd "$output" && pwd)"
command -v podman >/dev/null || { echo "make_fixture.sh: podman is not on PATH" >&2; exit 2; }

work="$(mktemp -d "${TMPDIR:-/tmp}/happy_fixture.XXXXXX")"
trap 'rm -rf "$work"' EXIT

in_image() {
    podman run --rm -v "$work:$MOUNT" -w "$MOUNT" "$IMAGE" "$@"
}

cp "$here/ref.fa" "$here/ref.fa.fai" "$here/truth.vcf" "$here/query.vcf" \
    "$here/run.confident.bed" "$here/strata.tsv" "$work/"
mkdir "$work/strata" "$work/out"
cp "$here"/strata/*.bed "$work/strata/"

for vcf in truth query; do
    in_image "$BGZIP" -f "$vcf.vcf"
    in_image "$TABIX" -f -p vcf "$vcf.vcf.gz"
done
in_image "$RTG" format -o ref.sdf ref.fa >/dev/null

happy() {
    in_image "$HAPPY" truth.vcf.gz query.vcf.gz -f run.confident.bed -r ref.fa \
        -o "out/$1" --engine=vcfeval --engine-vcfeval-template ref.sdf --threads=1 \
        "${@:2}"
}
happy run
happy stratified --stratification strata.tsv

for name in run.vcf.gz run.vcf.gz.tbi run.summary.csv \
        stratified.vcf.gz stratified.vcf.gz.tbi stratified.summary.csv \
        stratified.extended.csv; do
    cp "$work/out/$name" "$output/$name"
done
echo "make_fixture.sh: wrote the hap.py fixture to $output"
