#!/usr/bin/env bash
set -euo pipefail

CONTAINER_NAME="${SNP_PIPELINE_CONTAINER_NAME:-snp-pipeline-dev}"
# Siblings are found beside this script, through any symlink to it, never in the
# working directory: that is a study's root, which has no run_caller.sh.
script_dir="$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")"
POP_VAR_CALLER_REPO_DIR="${SNP_PIPELINE_POP_VAR_CALLER_REPO_DIR:-/opt/pop_var_caller}"
# The binary `cargo build --release` leaves in the checkout. It is run as it is:
# nothing here builds it, so a run names what it ran by the binary's sha256.
PVC_BINARY="${POP_VAR_CALLER_REPO_DIR}/target/release/pvc"

print_usage() {
  echo "Usage (managed, with telemetry): $0 --manifest <manifest.yaml> --output-dir <dir> [--caller-arg <arg> ...]"
  echo "Usage (pipeline): $0 run-pipeline --reference <ref.fa> [--fai <ref.fa.fai>] [--catalog <ref.repeats.parquet>] --alignment <sample.cram|bam> --work-dir <dir> --output-vcf <raw.vcf.gz> (--defaults|--fit|--parameters <file>) [--threads N] [--regions regions.bed] [--discard-psp] [--walk-arg <arg> ...] [--fit-arg <arg> ...] [extra call-from-psps args...]"
  echo "Usage (raw): $0 <pvc args...>"
}

run_pvc() {
  if [[ "${SNP_PIPELINE_IN_CONTAINER:-0}" != "1" ]] && command -v podman >/dev/null 2>&1; then
    local env_args=()
    if [[ -n "${RAYON_NUM_THREADS:-}" ]]; then
      env_args=(--env "RAYON_NUM_THREADS=${RAYON_NUM_THREADS}")
    fi
    podman exec ${env_args[@]+"${env_args[@]}"} --workdir /workspace "${CONTAINER_NAME}" bash -c '
      set -euo pipefail
      binary="$1"
      shift
      if [[ ! -x "$binary" ]]; then
        echo "No pvc binary at ${binary}: pop_var_caller has not been built. Build it in the checkout, on its current branch: cd ${binary%/target/release/pvc} && cargo build --release" >&2
        exit 1
      fi
      exec "$binary" "$@"
    ' _ "${PVC_BINARY}" "$@"
  else
    if [[ ! -x "${PVC_BINARY}" ]]; then
      echo "No pvc binary at ${PVC_BINARY}: pop_var_caller has not been built. Build it in the checkout, on its current branch: cd ${POP_VAR_CALLER_REPO_DIR} && cargo build --release" >&2
      # return, not exit: a run-pipeline stage records its row before it stops.
      return 1
    fi
    "${PVC_BINARY}" "$@"
  fi
}

if [[ $# -eq 0 ]]; then
  print_usage
  exit 1
fi

if [[ "$1" == "--manifest" ]]; then
  manifest=""
  output_dir=""
  caller_args=()

  while [[ $# -gt 0 ]]; do
    case "$1" in
      --manifest)
        manifest="$2"
        shift 2
        ;;
      --output-dir)
        output_dir="$2"
        shift 2
        ;;
      --caller-arg)
        caller_args+=("$2")
        shift 2
        ;;
      *)
        echo "Unknown argument: $1" >&2
        print_usage
        exit 2
        ;;
    esac
  done

  if [[ -z "$manifest" || -z "$output_dir" ]]; then
    echo "Both --manifest and --output-dir are required in managed mode." >&2
    exit 2
  fi

  cmd=("${script_dir}/run_caller.sh" "--caller" "pop_var_caller" "--manifest" "$manifest" "--output-dir" "$output_dir")
  for arg in "${caller_args[@]}"; do
    cmd+=("--caller-arg" "$arg")
  done
  exec "${cmd[@]}"
fi

# One sample, end to end, inside the development container (its paths are the
# container's): generate-psps walks the sample's reads once into a psp,
# estimate-parameters fits the model's numbers from that psp (--fit only; the
# toolkit's default is --defaults, pvc's compiled-in numbers, because a fit of
# one whole-genome sample takes about 40-60 h), and call-from-psps calls it.
# call-from-psps has no --regions: it calls over the ground the psp records.
# The walk covers whole the contigs --regions names, because neither the psp
# nor the call depends on the BED then, and one psp serves any later region
# set over those contigs; the VCF is then restricted to the records whose POS
# lies inside --regions, as the other callers' intervals restrict theirs.
# (Walking a fragmented BED was measured several times slower with the
# retired pileup; that has not been measured for pvc's walk.)
#
# --walk-arg <arg> passes one argument to generate-psps, --fit-arg <arg> one to
# estimate-parameters; any other unknown argument goes to call-from-psps.
# What counts as a repeat (--min-copies, --min-period, --max-period,
# --max-str-len, --max-str-bundle-len, --min-purity) and which ground goes to
# the SNP/indel model (--call-satellites, --generic-path-only) are the walk's
# alone as of pop_var_caller 04077a95: every psp records them, and
# estimate-parameters and call-from-psps follow the psps and take none of them.
# They are refused among the fit's and the call's arguments before the walk, as
# are options of earlier command lines and what this wrapper hands a stage
# itself, which pvc would refuse only when their stage starts. (These lists are
# pop_var_caller_cli's; tests/test_pop_var_caller_wrapper.py checks this copy
# against them.)
#
# --catalog is required, except when the walk is given --generic-path-only:
# that walk reads no repeat catalog, and pvc refuses one named to any stage of
# its run, so none is passed (and one given here is refused).
if [[ "$1" == "run-pipeline" ]]; then
  shift

  reference=""
  fai=""
  catalog=""
  alignment=""
  work_dir=""
  output_vcf=""
  threads=""
  regions=""
  parameters=""
  fit=false
  defaults=false
  discard_psp=false
  walk_args=()
  fit_args=()
  call_args=()

  # An option that takes a value must be given one: set -u would otherwise
  # stop on an unbound $2 with no word of which option lacked it.
  need_value() {
    if [[ $# -lt 2 ]]; then
      echo "run-pipeline: $1 takes a value, and nothing follows it." >&2
      exit 2
    fi
  }
  while [[ $# -gt 0 ]]; do
    case "$1" in
      --reference|--fai|--catalog|--alignment|--work-dir|--output-vcf|--threads|--regions|--parameters|--walk-arg|--fit-arg)
        need_value "$@"
        ;;
    esac
    case "$1" in
      --reference) reference="$2"; shift 2 ;;
      --fai) fai="$2"; shift 2 ;;
      --catalog) catalog="$2"; shift 2 ;;
      --alignment) alignment="$2"; shift 2 ;;
      --work-dir) work_dir="$2"; shift 2 ;;
      --output-vcf) output_vcf="$2"; shift 2 ;;
      --threads) threads="$2"; shift 2 ;;
      --regions) regions="$2"; shift 2 ;;
      --parameters) parameters="$2"; shift 2 ;;
      --fit) fit=true; shift ;;
      --defaults) defaults=true; shift ;;
      --discard-psp) discard_psp=true; shift ;;
      --walk-arg) walk_args+=("$2"); shift 2 ;;
      --fit-arg) fit_args+=("$2"); shift 2 ;;
      --walk-arg=*|--fit-arg=*)
        echo "run-pipeline: ${1%%=*} takes its argument as the next word (${1%%=*} <arg>), not after '='." >&2
        exit 2
        ;;
      --pileup-arg|--pileup-over-contigs|--psp|--psp-dir)
        # The previous command line's options, refused rather than reinterpreted.
        echo "run-pipeline: $1 belongs to pop_var_caller's retired command line. Walk arguments are --walk-arg <arg>; the walk always covers whole the contigs --regions names; the psp goes to <work-dir>/psp, named after the alignment's @RG SM (<SM>.psp)." >&2
        exit 2
        ;;
      *) call_args+=("$1"); shift ;;
    esac
  done

  # Refused before anything runs: each would stop its stage only when it
  # starts, and the call starts after the walk, hours in.
  refuse() {
    echo "run-pipeline: $*" >&2
    exit 2
  }
  walk_only_options="--min-copies --min-period --max-period --max-str-len --max-str-bundle-len --min-purity --call-satellites --generic-path-only"
  is_walk_only() {
    [[ " ${walk_only_options} " == *" $1 "* ]]
  }
  generic_path_only=false
  for argument in ${walk_args[@]+"${walk_args[@]}"}; do
    case "${argument%%=*}" in
      --reference|--catalog|--alignment|--output-dir|--regions|--force)
        refuse "--walk-arg ${argument%%=*} is the wrapper's to pass generate-psps: set it with run-pipeline's own options." ;;
      --max-reads-per-position) refuse "--walk-arg ${argument%%=*} belongs to an earlier pvc command line; generate-psps' read cap is --max-depth." ;;
      --log) refuse "--walk-arg --log: generate-psps keeps one log beside each psp, <work-dir>/psp/<SM>.psp.log, and takes no --log." ;;
    esac
    case "$argument" in
      --generic-path-only=*|--call-satellites=*)
        refuse "--walk-arg ${argument}: ${argument%%=*} is a flag, which pvc takes with no value. Name it alone to set it, or leave it out." ;;
      --generic-path-only) generic_path_only=true ;;
    esac
  done
  if [[ "$generic_path_only" == true ]]; then
    for argument in ${walk_args[@]+"${walk_args[@]}"}; do
      case "${argument%%=*}" in
        --call-satellites|--min-copies|--min-period|--max-period|--max-str-len|--max-str-bundle-len|--min-purity)
          refuse "--walk-arg --generic-path-only and --walk-arg ${argument%%=*} are refused together by pvc generate-psps: --generic-path-only sorts no repeats and already sends satellites to the SNP/indel model. Keep one." ;;
      esac
    done
    if [[ -n "$catalog" ]]; then
      refuse "--catalog with --walk-arg --generic-path-only: that walk reads no repeat catalog, and pvc refuses one named to any stage of its run. Leave --catalog out."
    fi
  fi
  fit_threads=""
  fit_threads_given=0
  for index in "${!fit_args[@]}"; do
    argument="${fit_args[$index]}"
    if is_walk_only "${argument%%=*}"; then
      refuse "--fit-arg ${argument%%=*} is a generate-psps option, recorded in every psp, and estimate-parameters takes none: pass it as --walk-arg ${argument%%=*}."
    fi
    case "${argument%%=*}" in
      --reference|--catalog|--psp|--output|--force)
        refuse "--fit-arg ${argument%%=*} is the wrapper's to pass estimate-parameters: its inputs are the run's, its output <work-dir>/parameters.toml, and an earlier attempt's is replaced." ;;
      --str-param-estimates-at-once) refuse "--fit-arg --str-param-estimates-at-once was removed from pvc estimate-parameters; the fit's threads are --threads (the run's, unless --fit-arg --threads sets fewer)." ;;
      --log) refuse "--fit-arg --log: the fit's log is the wrapper's to place, <work-dir>/pvc_call_parameters.log." ;;
    esac
    case "$argument" in
      --threads)
        fit_threads_given=$((fit_threads_given + 1))
        if (( index + 1 >= ${#fit_args[@]} )); then
          refuse "--fit-arg --threads takes a value (--fit-arg --threads --fit-arg N), and nothing follows it."
        fi
        fit_threads="${fit_args[$((index + 1))]}"
        ;;
      --threads=*)
        fit_threads_given=$((fit_threads_given + 1))
        fit_threads="${argument#*=}"
        ;;
    esac
  done
  if (( fit_threads_given > 1 )); then
    refuse "--fit-arg --threads is given ${fit_threads_given} times; give it once."
  fi
  for argument in ${call_args[@]+"${call_args[@]}"}; do
    replacement=""
    if is_walk_only "${argument%%=*}"; then
      refuse "${argument%%=*} is a generate-psps option, recorded in every psp, and call-from-psps takes none: pass it as --walk-arg ${argument%%=*}."
    fi
    case "${argument%%=*}" in
      --output|--psp|--log|--force|--tmp-dir)
        refuse "${argument%%=*} is the wrapper's to set for call-from-psps: its psps are <work-dir>/psp, its VCF <work-dir>/call.vcf.gz (then --output-vcf), its log <work-dir>/pvc_calls.log, its scratch beside its VCF, and an earlier attempt's outputs are removed before the call." ;;
      --paralog-fdr) replacement="--hidden-dup-fdr" ;;
      --paralog-filter-tag) replacement="--hidden-dup-tag" ;;
      --max-cohort-locus-span) replacement="--max-locus-span" ;;
      --max-read-group-depth) replacement="--max-depth" ;;
      --cohort-locus-builder-regions-len) replacement="--locus-builder-regions-len" ;;
      --max-candidate-alleles) replacement="--max-generic-alleles" ;;
    esac
    if [[ -n "$replacement" ]]; then
      refuse "${argument%%=*} belongs to an earlier pvc command line; call-from-psps' option is ${replacement}."
    fi
  done

  required_inputs=(reference alignment work_dir output_vcf)
  if [[ "$generic_path_only" != true ]]; then
    required_inputs+=(catalog)
  fi
  for required in "${required_inputs[@]}"; do
    if [[ -z "${!required}" ]]; then
      echo "run-pipeline requires --${required//_/-}." >&2
      print_usage
      exit 2
    fi
  done
  modes=0
  [[ "$fit" == true ]] && modes=$((modes + 1))
  [[ -n "$parameters" ]] && modes=$((modes + 1))
  [[ "$defaults" == true ]] && modes=$((modes + 1))
  if [[ "$modes" -ne 1 ]]; then
    echo "run-pipeline requires exactly one of --fit, --parameters <file> and --defaults: where the model's numbers come from is never implied." >&2
    exit 2
  fi
  if [[ "$fit" != true && ${#fit_args[@]} -gt 0 ]]; then
    echo "run-pipeline: --fit-arg passes arguments to estimate-parameters, which only --fit runs." >&2
    exit 2
  fi
  if [[ -n "$threads" && ! "$threads" =~ ^[1-9][0-9]*$ ]]; then
    echo "run-pipeline: --threads must be a whole number above zero, not ${threads}." >&2
    exit 2
  fi
  fai="${fai:-${reference}.fai}"

  # A managed run's threads are the ones its caller slot reserved, so every
  # stage is held to them. rayon's pools are sized by RAYON_NUM_THREADS;
  # estimate-parameters takes --threads (as of pop_var_caller 04077a95; 0, its
  # default, takes every core), so the fit is passed the run's unless its
  # arguments set fewer, never more.
  if [[ -n "$threads" ]]; then
    export RAYON_NUM_THREADS="$threads"
  fi
  if [[ "$fit" == true ]]; then
    if (( fit_threads_given == 0 )) && [[ -n "$threads" ]]; then
      fit_args+=("--threads" "$threads")
    elif (( fit_threads_given == 1 )) && [[ -n "$threads" ]] \
      && { [[ ! "$fit_threads" =~ ^[1-9][0-9]*$ ]] || (( fit_threads > threads )); }; then
      echo "run-pipeline: --fit-arg --threads ${fit_threads:-(no value)} must be a whole number from 1 to the run's ${threads} threads: 0 would take every core, and more would take cores the run did not reserve." >&2
      exit 2
    fi
  fi
  psp_dir="${work_dir}/psp"
  timings="${work_dir}/stage_timings.tsv"
  mkdir -p "$psp_dir" "$(dirname "$output_vcf")"
  printf 'stage\tseconds\texit_code\n' > "$timings"

  # Runs one stage, timed, and records it; a failing stage ends the run with its code.
  stage() {
    local name="$1"
    shift
    local started="$EPOCHREALTIME" status=0
    printf '=== %s run-pipeline stage %s\n' "$(date -u +%FT%TZ)" "$name" >&2
    "$@" || status=$?
    awk -v name="$name" -v start="$started" -v end="$EPOCHREALTIME" -v status="$status" \
      'BEGIN { printf "%s\t%.3f\t%s\n", name, end - start, status }' >> "$timings"
    if [[ "$status" -ne 0 ]]; then
      echo "run-pipeline: stage ${name} failed (exit ${status})." >&2
      exit "$status"
    fi
  }

  walk_regions_args=()
  # The call writes into the work directory; the run's VCF is then this one
  # moved, or restricted to --regions. Each stage keeps its log in the work
  # directory too, where the run's audit finds it: the walk one per psp
  # (psp/<SM>.psp.log), the fit pvc_call_parameters.log, the call
  # pvc_calls.log (which records the parameters the call scored with).
  call_output="${work_dir}/call.vcf.gz"
  call_log="${work_dir}/pvc_calls.log"
  fit_log="${work_dir}/pvc_call_parameters.log"
  catalog_args=()
  if [[ "$generic_path_only" != true ]]; then
    catalog_args=("--catalog" "$catalog")
  fi
  if [[ -n "$regions" ]]; then
    walk_regions="${work_dir}/walk_regions.bed"
    # The contigs the regions name, whole, in the reference's order, from the
    # index the run declares (--fai), which need not sit beside the FASTA.
    awk 'BEGIN { FS = OFS = "\t" }
         NR == FNR { if ($1 !~ /^(#|track|browser)/ && NF >= 3) wanted[$1] = 1; next }
         ($1 in wanted) { print $1, 0, $2 }' "$regions" "$fai" > "$walk_regions"
    if [[ ! -s "$walk_regions" ]]; then
      echo "run-pipeline: no contig of ${regions} is in ${fai}." >&2
      exit 2
    fi
    walk_regions_args=("--regions" "$walk_regions")
  fi
  # A walk killed part-way leaves its psp under a name of its own,
  # <SM>.psp.<pid>.partial (10-14 GB on a whole genome), which no later walk
  # replaces. Only those exact names are removed.
  find "$psp_dir" -maxdepth 1 -type f -regextype posix-extended \
    -regex '.*/[^/]+\.psp\.[0-9]+\.partial' -delete

  walk_cmd=("generate-psps" "--reference" "$reference" ${catalog_args[@]+"${catalog_args[@]}"}
            "--alignment" "$alignment" "--output-dir" "$psp_dir"
            ${walk_regions_args[@]+"${walk_regions_args[@]}"} "--force"
            ${walk_args[@]+"${walk_args[@]}"})
  stage generate-psps run_pvc "${walk_cmd[@]}"

  if [[ "$fit" == true ]]; then
    parameters="${work_dir}/parameters.toml"
    # --force replaces an earlier attempt's parameters file and log.
    fit_cmd=("estimate-parameters" "--reference" "$reference" ${catalog_args[@]+"${catalog_args[@]}"}
             "--psp" "$psp_dir" "--output" "$parameters" "--log" "$fit_log" "--force"
             ${fit_args[@]+"${fit_args[@]}"})
    stage estimate-parameters run_pvc "${fit_cmd[@]}"
  fi

  model_args=("--defaults")
  if [[ -n "$parameters" ]]; then
    model_args=("--parameters" "$parameters")
  fi
  threads_args=()
  if [[ -n "$threads" ]]; then
    threads_args=("--threads" "$threads")
  fi
  # An earlier attempt's call is removed before this one: its VCF and log,
  # which pvc refuses to replace without --force once a call succeeded; the
  # <output>.tmp a killed call leaves; and the scratch directory a killed call
  # leaves in the VCF's directory (pvc_tmp_<random>, several times a compressed
  # VCF's size while the hidden-dup filter is on). Only those exact names.
  rm -f "$call_output" "${call_output}.tmp" "$call_log"
  find "$work_dir" -mindepth 1 -maxdepth 1 -type d -name 'pvc_tmp_*' -exec rm -rf {} +
  call_cmd=("call-from-psps" "--reference" "$reference" ${catalog_args[@]+"${catalog_args[@]}"}
            "--psp" "$psp_dir" "--output" "$call_output" "--log" "$call_log" "${model_args[@]}"
            ${threads_args[@]+"${threads_args[@]}"} ${call_args[@]+"${call_args[@]}"})
  stage call-from-psps run_pvc "${call_cmd[@]}"

  if [[ -n "$regions" ]]; then
    # -T, not -R: a streaming pass that keeps a record when its POS lies inside
    # a region (--targets-overlap pos), as freebayes --targets, GATK -L and
    # DeepVariant --regions keep the records that start there. -R would also
    # keep a deletion that starts before a region and reaches into it, and
    # needs an index. The unrestricted VCF is not kept: the psp is, and the
    # whole ground can be called again from it.
    # The regions' intervals alone, in a file named .bed: bcftools reads a
    # targets file as 0-based BED only by that suffix, and header lines are not
    # intervals.
    restrict_regions="${work_dir}/restrict_regions.bed"
    awk 'BEGIN { FS = OFS = "\t" } $1 !~ /^(#|track|browser)/ && NF >= 3 { print $1, $2, $3 }' \
      "$regions" > "$restrict_regions"
    stage restrict-to-regions bcftools view --no-version --targets-file "$restrict_regions" \
      --targets-overlap pos --output-type z --output "$output_vcf" "$call_output"
    rm -f "$call_output" "$restrict_regions"
  else
    mv -f "$call_output" "$output_vcf"
  fi

  if [[ "$discard_psp" == true ]]; then
    rm -f "$psp_dir"/*.psp
  fi
  exit 0
fi

run_pvc "$@"
