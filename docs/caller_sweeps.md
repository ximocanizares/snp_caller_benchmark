# Running a sweep of caller runs

`snp_pipeline.caller_sweep` (also `scripts/run_caller_sweep.py`) runs a
study's plan of managed caller runs one after another, each through
`snp_pipeline.run_caller` with its manifest. A study's launcher pins *what*
runs -- samples, coverages, seeds, callers, manifests, run ids, regions -- by
writing the plan; the executor owns *how*:

- **Host or container.** freebayes, gatk and pop_var_caller run inside the
  development container ([container.md](container.md)) through `podman exec
  --workdir /workspace`, with the development image's id and digest measured on
  the host and passed in as `SNP_PIPELINE_CONTAINER_IMAGE`,
  `SNP_PIPELINE_CONTAINER_IMAGE_ID` and `SNP_PIPELINE_CONTAINER_IMAGE_DIGEST`:
  podman is not installed in there, and those are the variables `run_caller`
  reads before it reaches for podman. deepvariant runs on the host, with the
  study's interpreter: its wrapper starts its own image with `podman run`, which
  the container cannot.
- **Preflight.** Before any run: the development image is inspected, the
  container must exist, be running and mount the study root at `/workspace`
  (the caller is handed `/workspace/<path>` for every input, so another mount
  makes every input a missing file); the host interpreter must exist and the
  caller image (DeepVariant's) must be pulled; and each selected caller's
  wrapper is asked for on the side that runs it (`python -m
  snp_pipeline.toolkit_scripts run_<caller>.sh`).
- **Validation first.** Every selected run's manifest must declare the plan's
  `caller` and `sample_id`, hold every `expect.<key>` value, and name inputs that
  exist. Per caller: gatk needs a sequence dictionary beside the reference
  (`<fasta without suffix>.dict`), freebayes a `reference_fasta_fai`,
  deepvariant a `params.model_type` and
  every input inside the study after symlinks (its container sees only the
  study, at `/input`). One bad run stops the sweep before anything has run.
- **Carrying on.** A failed run is logged with where to look
  (`<output_dir>/exit_status.json`, `stderr.log`), the sweep goes on, and it
  exits 1 at the end, listing the failures.
- **Resuming (`--resume`).** A run whose `exit_status.json` says success is
  skipped without entering a container; a run that left a non-empty output
  directory but did not succeed has it cleared and is started again, because
  `existing_output_policy: reuse` refuses a half-written bundle
  (`EXISTING_RUN_NOT_REUSABLE`) instead of starting over. `--force` (with
  `--resume`) reruns successes too. Without `--resume` every selected run is
  started again, as `run_caller` would be by hand.
- **Live runs.** Interrupting a sweep does not stop a container caller: the
  host only holds a `podman exec` client. So before clearing a leftover
  directory, `--resume` waits until no caller slot names that directory --
  running, or waiting to run into it -- and no run holds the whole caller
  budget
  ([callers.md](callers.md#caller-slots); every managed run reserves a slot
  under `results/.caller_slots/`) -- for up to `--caller-lock-wait` seconds
  (default `SNP_PIPELINE_CALLER_LOCK_WAIT`, else 7200) -- then reads
  `exit_status.json` again: a run that finished on its own is kept, not
  redone. Runs of other directories do not hold it back, and no slot is
  admitted while it clears. If the directory stays busy, the run is skipped
  and reported (`live caller run`), and its directory is left alone. A run
  that reserved nothing (`runtime.execution_lock: false`) is invisible to this
  check. The sweep itself runs its rows one after another; running rows in
  parallel is not supported yet.
- **One sweep at a time.** `--lock` names the sweep's own lock file; a second
  sweep holding it is refused.

## The plan

A TSV file with a header ([`config/caller_sweep_plan.example.tsv`](../config/caller_sweep_plan.example.tsv)).
Paths are relative to the study root, which is the working directory.

| Column | Meaning |
| --- | --- |
| `caller` | `freebayes`, `gatk`, `pop_var_caller` or `deepvariant` (required) |
| `sample_id` | the sample the manifest must declare (required) |
| `manifest` | the run's manifest (required) |
| `output_dir` | where the run writes its bundle (required) |
| `log` | the file the run's stdout and stderr are appended to (required) |
| `cell` | a label for the progress lines (default `<caller>/<sample_id>`) |
| `expect.<key>` | a value the manifest must hold at that dotted key, e.g. `expect.run.run_id` or `expect.inputs.intervals_bed` |
| any other column | an axis of the sweep, e.g. `coverage`, `seed` |

Rows run in the plan's order. `--select AXIS=VALUE` (repeatable) keeps the
rows with that value; values for one axis are alternatives, different axes
must all hold. `caller`, `sample_id` and every other axis can be selected; an
axis or value the plan does not have is refused rather than selecting nothing.
`--timings` appends one row per run -- the axes in plan order, then `seconds`
and `status` (`ok` or `fail`) -- which is the executor's view (podman startup
and caller slot waits included); the authoritative time is `duration_seconds` in the
run's `run_metadata.json`.

## Running it

From the study root, on the host, with the development container up
([container.md](container.md)) when a container caller is selected:

```bash
uv run python -m snp_pipeline.caller_sweep \
  --plan <plan.tsv> --lock results/.<sweep>.lock \
  --resume --timings results/<sweep>/timings.tsv \
  --select caller=gatk --select coverage=10
```

- `--check-only` validates everything and lists what would run;
  `--print-commands` validates everything and prints each command that would
  run, exactly as it would be run, with its log (`... >> <log> 2>&1`). Neither
  writes anything.
- `--caller-arg=<arg>` (repeatable) passes an argument through to every run,
  after the manifest's own `caller_args`.
- `--allow-in-container`: inside the development container
  (`SNP_PIPELINE_IN_CONTAINER=1`) a sweep is refused unless this is given; with
  it, the container callers run directly with the container's interpreter, and
  a host caller is still refused.
- `--container-name`, `--container-python`, `--image`, `--host-python` and
  `--caller-image` default to `SNP_PIPELINE_CONTAINER_NAME`
  (`snp-pipeline-dev`), `SNP_PIPELINE_CONTAINER_PYTHON`
  (`/opt/snp-pipeline-venv/bin/python`), `SNP_PIPELINE_IMAGE`
  (`localhost/snp-pipeline:py3.13.12`), `SNP_PIPELINE_HOST_PYTHON`
  (`.venv/bin/python`) and `SNP_PIPELINE_CALLER_IMAGE_ID`
  (`docker.io/google/deepvariant:1.10.0`).

A sweep outlives an ssh session; run it under `byobu`, `tmux` or `screen`.
Ctrl-C stops the executor, not the caller that was running (see live runs
above): rerun with `--resume`.

## A study launcher

A launcher is the study's pins and a plan, nothing else. The reference study's
`scripts/run_coverage_sweep.sh` is one: it writes one row per coverage, seed,
sample and caller -- the manifest `run_coverage_robustness_callers.py
--config <coverage run config> --manifests-only --no-prepare-alignments` wrote
from the study's coverage benchmark run config, the alignment and run id that manifest must name --
and runs the executor with `--resume` and `--timings`. In outline:

```bash
plan() {
  printf 'coverage\tseed\tsample_id\tcaller\tmanifest\toutput_dir\tlog\texpect.run.run_id\n'
  for coverage in 10 30; do
    for caller in freebayes deepvariant; do
      run_root="results/coverage_${coverage}x.seed42"
      printf '%s\t42\tHG002\t%s\t%s\t%s\t%s\t%s\n' "$coverage" "$caller" \
        "${run_root}/manifests/HG002/${caller}.yaml" "${run_root}/${caller}/HG002" \
        "results/coverage_sweep/logs/${coverage}x.HG002.${caller}.log" \
        "coverage_hg002_${coverage}x_seed42_${caller}"
    done
  done
}
exec .venv/bin/python -m snp_pipeline.caller_sweep --plan <(plan) \
  --lock results/.coverage_sweep.lock --resume "$@"
```
