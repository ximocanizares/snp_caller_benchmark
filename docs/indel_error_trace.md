# Tracing pop_var_caller's INDEL errors

Why pop_var_caller got an INDEL wrong, for every hap.py INDEL FN and PASS FP
of one run: the builder re-runs the caller on the run's own inputs with its
per-locus explanation switched on, and classifies each error site.

**Parked.** pvc has `call-from-psps --explain-loci` and `inspect-psp` again
(2026-10-11, pop_var_caller main at a87ce7b6; `inspect-psp` is `pvc dev
inspect-psp` as of 04077a95), but the trace re-runs a managed
run's call as an earlier `run-pipeline` wrote it (`--psp-dir`, one psp
directory called with `--parameters` or `--defaults`). A managed run of pvc now
walks whole contigs into `intermediate/psp/`, calls with pvc's defaults unless
configured to fit (`intermediate/parameters.toml`) or given a parameters file
(`run_metadata.json` `caller_parameters` says which), and restricts its VCF to
the intervals afterwards, so the trace refuses
(`TRACE_PARKED`) before it asks anything of the container, until it is adapted
to that layout. It also reads the typed regions of the HipSTR loci build, now
from `pvc dev type-regions`, and its cross-check of those regions against the
caller's own walk reads report lines to be checked against what generate-psps
prints now. It also still passes the run's own `intervals_bed` as the loci
regions (the v2 equality, not v3's containment), and a run whose walk was given
`--generic-path-only` carries no `--catalog`, which its re-run must not add.

## Inputs

- A benchmarked run of pop_var_caller: an accuracy table whose sidecar
  records the results layout ([giab_coverage_benchmark.md](giab_coverage_benchmark.md#the-results-layout)),
  and the run's bundles and hap.py outputs under it.
- The samples' typed regions, built by the HipSTR loci build over the run's
  own BED ([ssr_hipstr.md](ssr_hipstr.md#build-the-loci)): named through the
  SSR benchmark run config whose loci directory holds them
  (`--ssr-run-config`), or directly as a directory under the machine's data
  root (`--loci-directory <directory>`, read as `<data>/<directory>/<SAMPLE>/`)
  for a run over a BED no SSR benchmark types.
- The machine configuration (`--config`).
- The development container, running, mounting the working directory (the
  study root) at `/workspace`, and the pop_var_caller checkout whose
  `target/release/pvc` is the binary the run ran: the run is identified by
  `caller_binary_sha256` in its `run_metadata.json`, which a re-run must
  match, not by the checkout's commit and a clean tree (the binary is run as it
  is, and a commit names no build). As parked, the trace still checks the
  commit and a clean tree (`TRACE_CALLER_NOT_BUILT` when nothing is built;
  `cargo build --release` in the checkout); adapting it replaces that check
  with the binary's sha256.

## Run

From the study root, on the host:

```bash
uv run python ../snp_caller_benchmark/scripts/build_pop_var_caller_indel_fn_traces.py \
  --accuracy results/trio_benchmark/tables/accuracy.tsv \
  --coverage 300 --seed 42 \
  --ssr-run-config config/<ssr benchmark>.yaml
```

A cell of the coverage benchmark is named by `--coverage` and `--seed`; a run
named by its directory -- benchmarked with `full_coverage.run_id: directory` --
by `--run-id <run_id>`, with its own accuracy table and, when no SSR benchmark
types its BED, `--loci-directory`:

```bash
uv run python ../snp_caller_benchmark/scripts/build_pop_var_caller_indel_fn_traces.py \
  --accuracy results/<run_id>/tables/accuracy.tsv \
  --run-id <run_id> \
  --loci-directory <loci directory>
```

For each sample it (steps 2 and 3 only for a sample with INDEL errors):

1. reads hap.py's INDEL FN and PASS FP inside the confident regions
   (genotype errors included) and refuses unless their counts are the
   accuracy table's;
2. re-runs `pop_var_caller call-from-psps` in the container on the run's own
   psps with the run's own arguments (from its `run_metadata.json`, checked
   against its `command.sh`), adding `--explain-loci` over windows around the
   errors, and refuses unless the re-run VCF is the run's record by record and
   its report agrees with the run's `stdout.log`;
3. runs `pvc dev inspect-psp` over the same windows;
4. reads and checks its typed regions, typed over the run's own BED, and
   classifies every error site (`missing_data`, `not_called`,
   `genotype_error`, with a finer cause and the SSR stratum), by the rules of
   `snp_pipeline.benchmark.indel_error_trace`.

Nothing is written until every sample has been read, re-run and checked. The
caller's temporary files go to the container's `/tmp` and are removed.

No VCF is held whole (plan P3.5): hap.py's VCF is read a line at a time, once
for its errors -- keeping only their lines -- and once more, after the re-run,
for the truth variants over the loci the re-run built, which is every truth
variant the classification reads; the run's raw VCF and the re-run's (read
from the container a line at a time, `cat` through the engine) are compared
record by record as they come. What is held is the errors, the loci and the
truth variants over them: on a synthetic 5M-line hap.py VCF, 41 MB where
reading it whole took 8.9 GB. The tables are byte for byte those of the trace
that read each VCF whole (`tests/test_indel_trace_golden.py`, with a stub
for the container).

- The second read of hap.py's VCF hands back an error's own line (the
  classification tells lines apart by identity) only when the line it reads
  at that line number is the one the first read held -- the same chrom, POS
  and REF. A VCF rewritten between the two reads is refused
  (`TRACE_HAPPY_VCF_CHANGED`) rather than explained with another record.
- A VCF whose `#CHROM` line comes after its records is refused
  (`TRACE_VCF_INVALID`).
- The re-run's VCF read through the engine fails with `TRACE_CALLER_FAILED`
  and the end of `cat`'s standard error in its message, as every other
  container step does; a read that stops early stops `cat`.

## Outputs

Under `results/diagnostics/pop_var_caller_indel_errors/<cell>/` (the cell is
e.g. `coverage_300x.seed42`, or the run id), or `--output-dir`:
`pop_var_caller_indel_errors.tsv` (one row per error),
`pop_var_caller_indel_error_explain_loci.tsv`,
`pop_var_caller_indel_error_inspect_psp.tsv`,
`pop_var_caller_indel_error_summary.tsv` and
`pop_var_caller_indel_error_cause_summary.tsv`, each with a `.metadata.json`
sidecar hashing every input it was built from. `--container` and `--engine`
name the development container and the container engine.
