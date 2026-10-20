# Running a caller

Every caller runs through one interface
([`design/common_caller_interface.md`](../design/common_caller_interface.md)):
a manifest in, a fixed output bundle out. The workflow runners
([giab_coverage_benchmark.md](giab_coverage_benchmark.md),
[repeatability.md](repeatability.md)) write manifests and call this interface
for you; this page is the interface itself, for one run by hand.

## One managed run

Start from the toolkit's example manifest. Real manifests name one machine's
paths and one run's parameters, so they stay out of git: keep them under the
study's `config/manifests/` (gitignored by the study template). A hand-written
manifest is not filled in from the machine configuration: every path in it is
written out, relative to the study root. Its `run.caller` names one caller, so
write one manifest per caller.

```bash
mkdir -p config/manifests
cp ../snp_caller_benchmark/config/manifests/manifest.example.yaml config/manifests/manifest.local.yaml
$EDITOR config/manifests/manifest.local.yaml   # caller, inputs, run identifiers

../snp_caller_benchmark/scripts/run_caller.sh --caller freebayes \
  --manifest config/manifests/manifest.local.yaml \
  --output-dir results/example_run/freebayes/<sample>
```

Run it on the host, from the study root, with the development container up
([container.md](container.md)): `run_caller.sh` measures the container's image
and the commit and dirtiness of the pop_var_caller checkout it mounts, then runs
`python -m snp_pipeline.run_caller` inside it. `--caller` is `freebayes`,
`gatk` or `pop_var_caller`; `--caller-arg` (repeatable) adds a
caller-specific argument. DeepVariant is the exception: it is started with
`podman run`, which the container cannot do, so its managed mode runs the
runner on the host with the study's environment -- use `run_deepvariant.sh
--manifest`, below, never `run_caller.sh --caller deepvariant`. Since that
runner then runs on the host, the host needs samtools, bcftools and tabix on
its `PATH`. Paths in the manifest are relative to the study root; the
container callers receive them as `/workspace/<path>`, and DeepVariant, which
gets the study root mounted read-only at `/input`, as `/input/<path>`. A study
whose `source/`, `data/` or `results/` are symlinks onto a data disk must let
DeepVariant's container see their targets at the same paths:
`SNP_PIPELINE_DEEPVARIANT_EXTRA_VOLUME=/media/<disk>:/media/<disk>:ro`
(`;`-separated volumes), or make_examples cannot open the reads. Its managed
runs also keep `run_deepvariant.sh`'s default memory cap, 8 GB, unless
`DEEPVARIANT_MEMORY_GB` is set: the runner exports `DEEPVARIANT_CPUS` from the
manifest's threads, but deliberately not its memory_gb, because a cgroup limit
above the machine's physical memory does not bind, and it would trade an
out-of-memory kill confined to the container for one the kernel aims anywhere
on the machine. A launcher that sets `DEEPVARIANT_MEMORY_GB` must therefore
keep it equal to the run config's DeepVariant `memory_gb` -- what its caller
slot reserves -- and change the two together.

What each caller needs beyond the example's inputs:

| Caller | Manifest requirements |
| --- | --- |
| freebayes, gatk | none; `inputs.intervals_bed` restricts the regions |
| deepvariant | `params.model_type` (e.g. `WGS`); the example's `null` is refused (`CALLER_PARAMETER_MISSING`) |
| pop_var_caller | `inputs.repeat_catalog` ([the repeat catalog](#the-repeat-catalog); none with `--walk-arg --generic-path-only`, which reads none: one named there is refused); optional `params.parameters` (`defaults`, the default, `fit`, or a parameters file; [why defaults](#pop_var_caller)), `params.keep_psp` (default true) and `params.binary_sha256`; any other key but the common ones is refused (`POP_VAR_CALLER_PARAMS_UNKNOWN`). With `inputs.intervals_bed` it walks the contigs the BED names whole and keeps the records starting inside it. `caller_args`: `--walk-arg <arg>` to `generate-psps`, `--fit-arg <arg>` to `estimate-parameters`, the rest to `call-from-psps` ([below](#pop_var_caller)) |

The output directory receives the bundle: `raw.vcf.gz`, `normalized.vcf.gz`,
`run_metadata.json`, `effective_config.yaml`, `command.sh`, `stdout.log`,
`stderr.log`, `resource_usage.jsonl` and `exit_status.json`. Exit code 0 is
not enough: the runner sorts and indexes the caller's `raw.vcf.gz`, validates
it, and writes `normalized.vcf.gz` from it with `bcftools norm` (multiallelic
records split, indels left-aligned against the reference).

`runtime.existing_output_policy` says what happens when the output directory
already holds files. `reuse` reuses a complete bundle whose execution
fingerprint matches, and **refuses** (`EXISTING_RUN_NOT_REUSABLE`) one that is
incomplete or was run with other parameters: point `--output-dir` elsewhere,
or set `replace`, which deletes the directory and runs again. `fail` refuses
any non-empty directory (`OUTPUT_DIRECTORY_EXISTS`). A changed parameter is
never served from a cache.

Each wrapper's managed mode is the same call:

```bash
../snp_caller_benchmark/scripts/run_freebayes.sh --manifest config/manifests/manifest.local.yaml \
  --output-dir results/example_run/freebayes/<sample>
../snp_caller_benchmark/scripts/run_gatk.sh --manifest config/manifests/manifest.local.yaml \
  --output-dir results/example_run/gatk/<sample>
../snp_caller_benchmark/scripts/run_deepvariant.sh --manifest config/manifests/manifest.local.yaml \
  --output-dir results/example_run/deepvariant/<sample>
../snp_caller_benchmark/scripts/run_pop_var_caller.sh --manifest config/manifests/manifest.local.yaml \
  --output-dir results/example_run/pop_var_caller/<sample>
```

### Caller slots

Managed runs started from the same study root share one budget of threads and
memory (`snp_pipeline.caller_slots`). A run first reads and validates its
manifest: one that cannot be read, or whose `resources` are missing or invalid
(`threads` a whole number above zero, `memory_gb` a finite number above zero),
fails at once and reserves nothing. Then it reserves the `resources.threads`
and `resources.memory_gb` its manifest declares, and starts once they fit
beside the runs already admitted and no admitted run names the same output
directory -- two runs of one directory never run together, as they never did
under the lock; until then it waits, saying once on stderr what it waits for.
A request larger than the whole budget is refused at once
(`CALLER_SLOT_EXCEEDS_BUDGET`, recorded in `exit_status.json`). DeepVariant
reserves the larger of its manifest's threads and an inherited
`DEEPVARIANT_CPUS`, which sizes its container (rounded up; one that is not a
number above zero is refused, `DEEPVARIANT_CPUS_INVALID`).

- **The budget** is the machine configuration's optional `execution` section,
  `max_threads` and `max_memory_gb` (see
  [`config/machine.example.yaml`](../config/machine.example.yaml)), read from
  `SNP_PIPELINE_CONFIG` or the study's `config/machine.local.yaml`. Only that
  section is read here: a mistake elsewhere in the file is for the stage that
  reads it to report, and does not stop caller runs. A `SNP_PIPELINE_CONFIG`
  that names no file is an error. A total the section leaves out, or a study
  without a machine configuration, is the machine's detected ceiling, as the
  population runners use: its logical CPUs, and 80 % of its memory (no memory
  limit where memory cannot be read); without a configuration the run says so
  once on stderr. `python -m snp_pipeline.project_config --check` prints both
  totals and where each came from.
- **One budget for all.** Each reservation records the budget its owner
  resolved -- the container and the host, or a runner given another machine
  configuration, may resolve different ones -- and a run is admitted against
  the smallest budget any live reservation holds. The record says which
  budget it was admitted under.
- **Reservations** are files under `results/.caller_slots/` of the working
  directory -- the study root, not the machine configuration's `roots.results`:
  one per run, holding its threads, memory, output directory, label, pid,
  host and budget. Each owner holds an `flock` on its own file while it runs,
  so a file whose owner died is recognised by its free lock -- between the
  container and the host, where pids mean nothing -- and removed. A live file
  that cannot be read blocks every admission until its owner ends: what it
  holds is unknown. Runs from another study, or another working directory, do
  not share the budget. Admission is not first come, first served: whichever
  waiting run fits when a slot frees starts.
- **The whole budget.** HipSTR runs, the population runners and their
  renormalization hold all of it (`caller_slots.reserve_whole_caller_budget`):
  they wait until no slot is running, and no slot is admitted while they wait
  or run, so they never overlap a managed caller run. It caps nothing: the
  population runners size their jobs from their own `runtime` totals.
- **Opting out.** A manifest with `runtime.execution_lock: false` reserves no
  caller slot and runs beside every other run, whatever the budget; the
  coverage runner writes that key with `--no-execution-lock`. Its wall time was
  measured with other runs competing for the machine.
- **Switching from the lock.** Runs started with a toolkit from before caller
  slots hold `results/.caller_execution.lock`, which slot-based runs do not
  see: let them finish before starting runs with this one.

`run_metadata.json` (`run_metadata_schema_version: caller-run-metadata-v2`)
records how the run was admitted, under `caller_slot`: `mode` (`slot` or
`skipped`), the `threads` and `memory_gb` reserved, `wait_seconds`, the
`budget` it was admitted under (`max_threads`, `max_memory_gb`, and per total
its `source`, `machine_config` or `detected`), and `admitted_beside`: how many
runs were already admitted then, their threads, memory and labels -- wall
times measured beside others contend for CPU and I/O. A skipped run has nulls
there. Beside it, `host` names the machine: `hostname`, `in_container`,
`cpu_model` (from `/proc/cpuinfo`), `logical_cpus` and `memory_gb`, each null
where it cannot be read; the development container takes the host's name
([container.md](container.md)). Neither enters the execution fingerprint:
where and beside what a run ran changes none of its outputs. Earlier records
carried an `execution_lock` block instead
([the migration note](../design/common_caller_interface.md#migration-note-run-metadata-v1-to-caller-run-metadata-v2)).

## The callers one by one

The wrappers also run the bare tool, which is useful for checking an install.
On the host they hand the command to the container with `podman exec`; inside
it they run it directly. Paths are the container's.

### FreeBayes and GATK

Installed in the image.

```bash
../snp_caller_benchmark/scripts/run_freebayes.sh --version
../snp_caller_benchmark/scripts/run_freebayes.sh -f /workspace/source/ref.fa /workspace/source/sample.bam \
  > results/freebayes/sample.vcf
../snp_caller_benchmark/scripts/run_gatk.sh --version
../snp_caller_benchmark/scripts/run_gatk.sh HaplotypeCaller -R /workspace/source/ref.fa \
  -I /workspace/source/sample.bam -O /workspace/results/gatk/sample.vcf.gz
```

### DeepVariant

DeepVariant runs from its own image, started on the host with `podman run`.
Pull the image first:

```bash
podman pull docker.io/google/deepvariant:1.10.0
```

Raw mode takes an input directory (mounted read-only as `/input`), an output
directory (`/output`), the model type, the reference, reads and output names
relative to those directories, and any further `run_deepvariant` arguments. The
container is capped at `DEEPVARIANT_MEMORY_GB` (default 8) and `DEEPVARIANT_CPUS`
(default 1):

```bash
../snp_caller_benchmark/scripts/run_deepvariant.sh \
  source results/deepvariant WGS ref.fa sample.bam sample.vcf.gz sample.g.vcf.gz \
  --num_shards=1
```

### pop_var_caller

The binary is `pvc`, built in the pop_var_caller checkout the container mounts
at `/opt/pop_var_caller` (`target/release/pvc`); its host location is
`container.pop_var_caller_repo` in the machine configuration, with no default.
The toolkit follows the checkout's current branch and runs the binary as it
is: nothing rebuilds it. Build it yourself after changing the checkout, on its
current branch, inside the container (which has the toolchain):

```bash
podman exec snp-pipeline-dev bash -lc 'cd /opt/pop_var_caller && cargo build --release'
../snp_caller_benchmark/scripts/run_pop_var_caller.sh --help
```

Before a run, the toolkit asks `pvc --help` (and `pvc dev --help` for a
developer tool) and refuses a binary without the subcommands that workflow runs
(`pop_var_caller_cli.REQUIRED_SUBCOMMANDS`): a run, `generate-psps` and
`call-from-psps`, and `estimate-parameters` only when it fits; the HipSTR loci
build, `dev type-regions`; the catalog build, `repeat-catalog`; adopting a
catalog, `dev type-regions`. pvc's developer tools (`type-regions`,
`inspect-psp`, `estimate-contamination`) sit under `pvc dev` as of
pop_var_caller 04077a95 (they were top-level at a87ce7b6), so a build where
`type-regions` is top-level is refused for lacking `dev type-regions`. The
refusal is `POP_VAR_CALLER_CLI_OUTDATED`, or `POP_VAR_CALLER_BINARY_MISSING`
when nothing is built. The retired `pop_var_caller` and `pop_var_caller_exp`
binaries are not run.

A run (managed or population) then asks each stage's `--help`
(`pvc generate-psps --help`, and so on) and refuses, before the walk, a binary
whose stage does not document every option that stage would be handed: what
the toolkit passes it and every option its pass-through arguments name
(`POP_VAR_CALLER_STAGE_OPTION_UNKNOWN`, naming each stage and option, and the
replacement of an option an earlier command line had). A build with the
current subcommands but not their options -- a87ce7b6 has no `--log` and no
`estimate-parameters --threads` -- is refused there, not when the fit or the
call starts hours later; so is a pass-through option the stage lacks (a
`--walk-arg --log`, a misspelt call option). Raw `run-pipeline` asks no help:
it refuses only the options it knows by name (below). `tests/test_pvc_command_lines.py` checks every command line the
toolkit builds against the subcommands' `--help`, captured in
`tests/fixtures/pvc_help/` (and, with `SNP_PIPELINE_TEST_PVC` naming a binary,
against that binary).

**Where the model's numbers come from: `defaults` unless configured.** A run
calls with pvc's compiled-in defaults (`call-from-psps --defaults`) unless its
manifest or run config says `fit` or names a parameters file. A fit is not the
default because of what it costs: `estimate-parameters` on one whole-genome
sample takes about 40-60 h (measured 2026-10-11: stratum 12 of 189 after
2 h 22 min). Defaults are not the same claim as a fit: pvc's defaults assume no
base-quality calibration, no contamination and no inbreeding, and its genotypes
are what the stored reads alone say under those assumptions. So every run
records which source it called with -- `run_metadata.json` `caller_parameters`
(`{"source": "defaults"}`, `{"source": "fit", "path", "sha256"}` or
`{"source": "file", "path", "sha256"}`), a population run manifest the same
-- and the manifests the coverage and repeatability runners write state
`params.parameters` explicitly, so arms called with different sources are never
mixed silently.

**Provenance.** A run records `caller_version`, the commit of the checkout
(as before), `caller_tree_dirty`, whether its tracked files differ from it,
and the binary that ran: `caller_binary`, `caller_binary_sha256` and
`caller_binary_version` (`pvc --version`). The commit says what the binary was
most likely built from; the sha256 is what ran, and is what population stages
are reused by. The binary is measured again when the run ends, and a run whose
binary was rebuilt meanwhile fails (`POP_VAR_CALLER_BINARY_CHANGED_DURING_RUN`).
A manifest may pin it, `params.binary_sha256` (a population config,
`callers.pop_var_caller.binary_sha256`): another build is refused before
anything runs (`POP_VAR_CALLER_BINARY_NOT_PINNED`).

**A managed run** is the wrapper's `run-pipeline` mode, three stages over one
sample, inside the container:

```bash
../snp_caller_benchmark/scripts/run_pop_var_caller.sh run-pipeline \
  --reference /workspace/<ref.fa> [--catalog /workspace/<ref.fa.repeats.parquet>] \
  --alignment /workspace/<sample.cram> --work-dir /workspace/<dir>/intermediate \
  --output-vcf /workspace/<dir>/raw.vcf.gz --threads 8 --defaults \
  --regions /workspace/<regions.bed> [--fai /workspace/<ref.fa.fai>]
```

1. `generate-psps` walks the sample's reads into `<work-dir>/psp/<SM>.psp`
   (named after the alignment's `@RG SM`), and pvc keeps its log beside it,
   `<SM>.psp.log`. It has no threads.
2. With `--fit` only, `estimate-parameters` fits the model's numbers from that
   psp into `<work-dir>/parameters.toml`, its log into
   `<work-dir>/pvc_call_parameters.log` (`--log`; `--force` replaces an earlier
   attempt's file and log); contamination is fitted with them unless
   `--fit-arg --skip-contamination`. It is passed `--threads` (pvc's own
   default, 0, takes every core): the run's, unless `--fit-arg --threads <n>`
   sets fewer (never more, and never 0; pvc says the fitted numbers are the
   same at any number). `RAYON_NUM_THREADS` is set to `--threads` for every
   stage. `--defaults` calls
   with the binary's compiled defaults, and `--parameters <file>` with a file;
   exactly one of the three is required. In a manifest, `params.parameters` is
   `defaults` (the default), `fit`, or a parameters file's study-relative path,
   which is then recorded, by its sha256, as the run's `parameters_file` input
   and refused up front when missing.
3. `call-from-psps` calls the psp with `--threads` into
   `<work-dir>/call.vcf.gz`, its log into `<work-dir>/pvc_calls.log` (`--log`),
   which records, among every setting, the parameters it scored with (pvc no
   longer writes them beside the VCF); that VCF becomes `--output-vcf`, moved,
   or restricted to `--regions` (below).

**Which ground the SNP/indel model calls.** By default pvc leaves satellites
uncalled (a repeat longer than `--max-str-len`, or a bundle longer than
`--max-str-bundle-len`). `--walk-arg --call-satellites` hands them to the
SNP/indel model; the catalog is still read. `--walk-arg --generic-path-only`
sends every repeat to it and reads no repeat catalog: then no stage is given
`--catalog` (pvc refuses one at every stage of such a run, since the psps
record the setting and the fit and the call follow them), the wrapper refuses
a `--catalog` given to it, and a manifest names no `inputs.repeat_catalog`:
one that does is refused (`POP_VAR_CALLER_GENERIC_PATH_ONLY_CATALOG`), so no
run records, hashes or fingerprints a catalog it did not read. One rule
decides it everywhere (`caller_interface.reads_repeat_catalog`): the coverage
and repeatability runners name no catalog for such a run and do not require
one built, and a caller sweep refuses a manifest that names one. Both are
flags: `--generic-path-only=false` or `--call-satellites=<value>` is refused
(`POP_VAR_CALLER_WALK_FLAG_WITH_VALUE`), as pvc would. pvc refuses
`--generic-path-only` with `--call-satellites` or with any setting of what
counts as a repeat; the toolkit refuses the same before the walk
(`POP_VAR_CALLER_GENERIC_PATH_ONLY_CONFLICT`; a population run,
`IBS_POP_VAR_CALLER_GENERIC_PATH_ONLY_CONFLICT`, records `repeat_catalog: null`
and requires no catalog). With `--generic-path-only` a fit fits no stutter, and
a satellite's own length variation mostly stays uncalled under either option
(loci wider than `--max-locus-span` are not called).

**Regions.** `call-from-psps` has no `--regions`: it calls over the ground
the psps record, which is what `generate-psps` walked. So with `--regions`
(a manifest's `inputs.intervals_bed`) the walk covers whole the contigs the
BED names (`<work-dir>/walk_regions.bed`, in the reference's order, from the
index `--fai` names, by default `<reference>.fai`; a manifest passes its
`reference_fasta_fai`): the psp and the call then do not depend on the BED, and
one psp serves any later region set over those contigs. (Walking a fragmented
BED, such as a benchmark's confident BED, was measured several times slower
than whole contigs with the retired pileup; that has not been measured for
pvc's walk.) The call's VCF is then restricted with
`bcftools view -T <bed> --targets-overlap pos`: a record is kept when its POS
lies inside the BED, as freebayes `--targets`, GATK `-L` and DeepVariant
`--regions` keep the records starting there. `-R` (index-based, overlap) would
also keep a deletion starting before an interval and reaching into it. The
unrestricted VCF is deleted once restricted; the psp is kept
(`params.keep_psp: false`, or `--discard-psp`, deletes it after the call) and
can be called again over its whole ground. A study that calls whole contigs
(a `calling_regions` of whole chromosomes) restricts nothing.

**Arguments.** `--walk-arg <arg>` passes one argument to `generate-psps`,
`--fit-arg <arg>` one to `estimate-parameters` (only with `--fit`); any other
argument goes to `call-from-psps` (e.g. `--min-site-quality 0`,
`--hidden-dup-fdr 0`). What counts as a repeat (`--min-copies`,
`--min-period`, `--max-period`, `--max-str-len`, `--max-str-bundle-len`,
`--min-purity`) and which ground the SNP/indel model calls
(`--call-satellites`, `--generic-path-only`) are the walk's alone as of
pop_var_caller 04077a95: every psp records them, and `estimate-parameters` and
`call-from-psps` read them from the psps and take none of them. So they are
given as `--walk-arg`s, and one among the fit's or the call's arguments is
refused before the walk (`POP_VAR_CALLER_WALK_OPTION_IN_FIT_ARGS`,
`POP_VAR_CALLER_WALK_OPTION_IN_CALL_ARGS`; the wrapper refuses them too). A
manifest's `caller_args` may not restate what the manifest decides (the paths,
`--threads`, `--regions`, the parameters source, nor through a `--walk-arg` or
`--fit-arg` what the wrapper hands that stage, nor the stages' `--log`, the
call's `--force` or its `--tmp-dir`, whose scratch stays beside its VCF where a
killed call's is found: `POP_VAR_CALLER_CALLER_ARG_RESERVED`);
`--walk-arg`/`--fit-arg` take their argument as the next item, so
`--walk-arg=<arg>` or a trailing one is refused (`POP_VAR_CALLER_CALLER_ARG_INVALID`);
`--fit-arg` without `fit` is refused (`POP_VAR_CALLER_FIT_ARGS_WITHOUT_FIT`), as is
a fit given more threads than the run's, or 0, or `--threads` twice
(`POP_VAR_CALLER_FIT_THREADS_INVALID`).

Options of earlier command lines are refused, naming what replaced them
(`POP_VAR_CALLER_CALLER_ARG_RETIRED`, before the walk; pvc would refuse the
call's only when the call starts): the previous wrapper's `--pileup-arg`,
`--pileup-over-contigs`, `--psp` and `--psp-dir` (the psp is `<SM>.psp`, after
the alignment's `@RG SM`); and pvc's renames as of 04077a95 (its
`doc/devel/ng/spec/command_line.md` §4.3 and §5.4; `--str-param-estimates-at-once`,
pvc's `src/cli/estimate_parameters.rs` `refuse_removed_options`):

| Stage | Retired | Its replacement |
|---|---|---|
| call-from-psps | `--paralog-fdr` | `--hidden-dup-fdr` |
| call-from-psps | `--paralog-filter-tag` | `--hidden-dup-tag` (the VCF filter is `hiddenDup`) |
| call-from-psps | `--max-cohort-locus-span` | `--max-locus-span` |
| call-from-psps | `--max-read-group-depth` | `--max-depth` (which also sets the read cap) |
| call-from-psps | `--cohort-locus-builder-regions-len` | `--locus-builder-regions-len` |
| call-from-psps | `--max-candidate-alleles` | `--max-generic-alleles` (repeat loci keep their own limit) |
| generate-psps | `--max-reads-per-position` | `--max-depth` |
| estimate-parameters | `--str-param-estimates-at-once` | `--threads` |

`call-from-psps --max-reads-per-position` is not retired: it is a Developer
option that follows `--max-depth`.

**What it leaves.** `intermediate/psp/<sample>.psp` and its log
`<sample>.psp.log`, `intermediate/parameters.toml` and
`intermediate/pvc_call_parameters.log` (with `--fit`),
`intermediate/pvc_calls.log`, `intermediate/walk_regions.bed` and
`intermediate/stage_timings.tsv`, each stage's wall time and exit code, which
`run_metadata.json` copies as `caller_stages` (a stage stopped before the
binary ran -- none built -- still has its row); `run_metadata.json` `outputs`
lists the logs with the psp and the fit. A psp is large: 13.8 GB for a
10x whole chr1-22 sample (2026-10-11 preview). Before the walk, the wrapper
removes what a killed walk left, `<SM>.psp.<pid>.partial` (exact names only),
and before the call an earlier attempt's call: `call.vcf.gz`, `call.vcf.gz.tmp`,
`pvc_calls.log` (pvc refuses to write over the log of a call that succeeded)
and the `pvc_tmp_*` scratch directories a killed call leaves in the work
directory (several times a compressed VCF's size while the hidden-dup filter is
on). A re-run in the same run directory therefore needs no `--force`, and the
log left is always the last call's.

Anything that is not a wrapper mode goes to `pvc` unchanged (raw mode, from
`/workspace`, so give it `/workspace/...` paths), e.g. `run_pop_var_caller.sh
dev inspect-psp --psp ... --regions ...`.

The INDEL error trace is parked: pvc has `call-from-psps --explain-loci` and
`dev inspect-psp`, but the trace re-runs a managed run's call in an earlier layout,
and refuses (`TRACE_PARKED`) until it is adapted. The HipSTR loci build runs
`pvc dev type-regions` ([ssr_hipstr.md](ssr_hipstr.md)).

### GLnexus

Used by the population DeepVariant + GLnexus runner, inside the container:

```bash
../snp_caller_benchmark/scripts/run_glnexus.sh --config DeepVariant --bed <regions.bed> \
  --list <gvcfs.list> --output-bcf <cohort.bcf> --output-vcf <raw.vcf.gz> --threads 4
```

## The repeat catalog

pvc segments every walk, fit and call against a catalog of the reference's
tandem repeats, built once by `pvc repeat-catalog`. Its subcommands default to
`<reference>.repeats.parquet` beside the FASTA; the toolkit always names the
catalog explicitly (`--catalog`), and pvc refuses psps walked under another.
A run whose walk is given `--generic-path-only` reads none, and is handed none
(above).

The catalog is `references.<name>.repeat_catalog` in the machine
configuration; when none is declared, `<fasta>.repeats.parquet` beside the
FASTA. A study's sources are read-only, so declare one under the data root,
named `<fasta name>.repeats.parquet`, and build it from the study root, with the
development container up:

```bash
uv run python -m snp_pipeline.repeat_catalog --reference <name> [--threads N]
```

It runs `pvc repeat-catalog --reference <fasta> --output <catalog> --threads N`
in the container (one thread built GRCh38's in 327 s, 224 MB; each thread
holds a whole contig in memory) and writes beside the catalog -- never under
the machine's `roots.source`, which it refuses (`REPEAT_CATALOG_UNDER_SOURCE`):

- `<catalog>.build.json`, the build record (written whole, by rename): the
  catalog's sha256 and size, the reference, the command, the pvc that built
  it (commit, dirtiness, binary sha256 and version), pvc's log of the build
  (`log`: `<catalog>.log`, path and sha256), `origin: built`. A
  `<catalog>.log` left beside an absent catalog (a failed build's) is removed
  before building, since pvc refuses to write over it without `--force`. An
  existing catalog with a matching record for the same reference FASTA is
  reused (another FASTA: `REPEAT_CATALOG_REFERENCE_MISMATCH`); one without, or
  whose bytes no longer match it, is refused (`REPEAT_CATALOG_UNRECORDED`)
  unless `--force` rebuilds it -- every psp walked under the old one is then
  refused by pvc. `--force` also replaces a record that cannot be read
  (`REPEAT_CATALOG_RECORD_INVALID` without it).
- the reference view, `<catalog without .repeats.parquet>` and its `.fai`:
  links to the FASTA and its index. `pvc dev type-regions` has no `--catalog`; it
  reads the catalog beside the reference it is given, so the HipSTR loci build
  gives it the view. A link inside the workspace is relative, one to a data
  disk the container mounts at the same path is its real path.

**Adopting a catalog built elsewhere.** `--adopt` records an existing
catalog without rebuilding or touching it:

```bash
uv run python -m snp_pipeline.repeat_catalog --reference <name> --adopt
```

It compares the catalog's header (its Parquet footer: contig names, order,
lengths, per-contig MD5 and reference MD5) with the FASTA's own, read whole
(a few minutes on a human genome), then runs `pvc dev type-regions` over one base
through the reference view, which opens the catalog only if this pvc build
wrote it and its contig table matches the `.fai`. (type-regions reads the
`.fai` alone, so it checks no digest itself: a catalog of other bases with the
same contigs passes it, which is why the toolkit compares the digests.) A
mismatch is `REPEAT_CATALOG_ADOPT_REFUSED`, a file without pvc's header
`REPEAT_CATALOG_HEADER_UNREADABLE`. It then writes the reference view and the
record, `origin: adopted`, with `caller: null` (who built it is not known) and
`verification` (what was compared, the header, and the pvc that checked it).
An adopted catalog is reused like a built one.

`project_config --check` lists each reference's catalog and whether it is
built, but does not require it, as it does not require the vcfeval SDF: the
toolkit builds both. Every pop_var_caller run refuses a missing one
(`POP_VAR_CALLER_CATALOG_MISSING`), and the coverage runner before it writes a
manifest. A run records the catalog among its inputs with its sha256
(`inputs.repeat_catalog`; a population run, `repeat_catalog`).

## Checking contig compatibility

Before a run, the contig compatibility page shows whether a manifest's
reference index, alignment header, BED and truth VCF agree on contig names and
lengths; see [dashboards.md](dashboards.md#contig-compatibility).
