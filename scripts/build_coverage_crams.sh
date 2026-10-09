#!/usr/bin/env bash
set -euo pipefail

project_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# Runs where it is called from -- a study's root -- so the paths it is handed
# resolve against the study, with the study's environment. This script used to
# `cd` here first, so since the repositories split it read and wrote the
# toolkit's tree. Same defect, same fix as run_repeatability.sh.
#
# The module is this toolkit's, whatever the working directory's environment
# imports: a study's editable install names the main checkout, and a script run
# from another checkout or worktree would otherwise pair this file with another
# tree's Python half. Same reasoning as container.sh's own_python.
PYTHONPATH="${project_root}/src${PYTHONPATH:+:${PYTHONPATH}}" \
  exec uv run --frozen python -m snp_pipeline.coverage_single_pass "$@"
