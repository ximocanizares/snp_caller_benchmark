#!/usr/bin/env bash
# Make a new study from this toolkit's template:
#
#   <toolkit>/scripts/new_study.sh <directory>
#
# The directory must be new or empty and sit beside this toolkit's checkout,
# which must be named snp_caller_benchmark. It runs before the study has an
# environment, so it takes the machine's python3 (any 3.10 or later; it needs
# only the standard library), or SNP_PIPELINE_NEW_STUDY_PYTHON.
set -euo pipefail

toolkit_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
python="${SNP_PIPELINE_NEW_STUDY_PYTHON:-python3}"
if ! command -v "$python" >/dev/null 2>&1; then
  echo "ERROR No ${python} on PATH. Install Python 3, or name an interpreter with" \
    "SNP_PIPELINE_NEW_STUDY_PYTHON." >&2
  exit 1
fi

PYTHONPATH="${toolkit_root}/src${PYTHONPATH:+:${PYTHONPATH}}" \
  exec "$python" -m snp_pipeline.new_study "$@"
