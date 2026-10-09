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
and the pop_var_caller checkout it mounts, then runs
`python -m snp_pipeline.run_caller` inside it. `--caller` is `freebayes`,
`gatk` or `pop_var_caller`; `--caller-arg` (repeatable) adds a
caller-specific argument. DeepVariant is the exception: it is started with
`podman run`, which the container cannot do, so its managed mode runs the
runner on the host with the study's environment -- use `run_deepvariant.sh
--manifest`, below, never `run_caller.sh --caller deepvariant`. Since that
runner then runs on the host, the host needs samtools, bcftools and tabix on
its `PATH`. Paths in the manifest are relative to the study root; the
container callers receive them as `/workspace/<path>`, and DeepVariant, which
gets the study root mounted read-only at `/input`, as `/input/<path>`.

What each caller needs beyond the example's inputs:

| Caller | Manifest requirements |
| --- | --- |
| freebayes, gatk | none; `inputs.intervals_bed` restricts the regions |
| deepvariant | `params.model_type` (e.g. `WGS`); the example's `null` is refused (`CALLER_PARAMETER_MISSING`) |
| pop_var_caller | none; `inputs.intervals_bed` restricts both of its stages. `caller_args` go to `var-calling`, except `--pileup-arg <arg>`, which passes one argument to `pileup` |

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

Built and run from the pop_var_caller checkout the container mounts at
`/opt/pop_var_caller`; its host location is `container.pop_var_caller_repo` in
the machine configuration, with no default. The first run compiles it in release
mode, and a source change in the checkout is picked up by the next run. The
commit recorded as each run's `caller_version` is the checkout's.

```bash
../snp_caller_benchmark/scripts/run_pop_var_caller.sh --help
```

The toolkit follows the checkout's current branch and its command line, whose
calling pipeline has two stages: `pileup` walks one sample's reads into a
`.psp`, and `var-calling` calls `.psp` files into a VCF. A managed run is the
wrapper's `run-pipeline` mode, which runs both over the same regions:

```bash
../snp_caller_benchmark/scripts/run_pop_var_caller.sh run-pipeline \
  --reference /workspace/<ref.fa> --alignment /workspace/<sample.cram> \
  --psp /workspace/<dir>/intermediate/<sample>.psp \
  --output-vcf /workspace/<dir>/raw.vcf.gz --threads 8 --regions /workspace/<regions.bed>
```

`--pileup-arg <arg>` passes one argument to `pileup`; any other argument goes to
`var-calling`. `--pileup-over-contigs` has `pileup` walk whole each contig `--regions`
names (the BED it writes beside the psp, `<sample>.pileup_regions.bed`), and
restricts only `var-calling` to the regions: `pileup` is several times slower
over a fragmented BED, such as a GIAB confident BED, than over the same bases in
one interval. Calls near an interval's edge may then differ from a run that
restricts both stages, since `pileup` no longer clips reads there. The options of the retired walk/fit/call pipeline (`--catalog`,
`--parameters`, `--defaults`, `--psp-dir`) are refused. Anything that is not a
wrapper mode goes to `pop_var_caller` unchanged (raw mode, run in the
checkout's directory, so give it `/workspace/...` paths).

`pileup` requires an alignment whose header says `@HD SO:coordinate` and
carries an `M5` on every `@SQ`, and the reference's `.fai` must list the same
contigs in the same order. Without `--pileup-arg`/`caller_args` the caller runs
with its own defaults (BAQ and the DUST filter on, `--min-qual 30`).

The INDEL error trace (`call-from-psps --explain-loci`, `inspect-psp`) uses
subcommands the current branch does not have. It asks the binary's `--help`
first and refuses (`TRACE_CALLER_CLI_UNSUPPORTED`) before running anything.
The HipSTR loci build runs `type-regions` of the caller's experimental second
binary, `pop_var_caller_exp`, and checks that binary's `--help` the same way
(`HIPSTR_LOCI_CALLER_CLI_UNSUPPORTED`; [ssr_hipstr.md](ssr_hipstr.md)).

### GLnexus

Used by the population DeepVariant + GLnexus runner, inside the container:

```bash
../snp_caller_benchmark/scripts/run_glnexus.sh --config DeepVariant --bed <regions.bed> \
  --list <gvcfs.list> --output-bcf <cohort.bcf> --output-vcf <raw.vcf.gz> --threads 4
```

## The repeat catalog

No caller needs one. The current pop_var_caller calls SNPs and INDELs from
the reference alone, and has no `repeat-catalog` subcommand. Its SSR pipeline
builds its own catalog with `ssr-catalog`, which the toolkit does not run.

`references.<name>.repeat_catalog` stays an optional key of the machine
configuration, so a configuration that declares one still loads, and
`project_config --check` still requires a declared one to exist. No stage reads
it. The HipSTR loci build, which used to, now runs `pop_var_caller_exp
type-regions`, which scans the reference itself ([ssr_hipstr.md](ssr_hipstr.md)).

## Checking contig compatibility

Before a run, the contig compatibility page shows whether a manifest's
reference index, alignment header, BED and truth VCF agree on contig names and
lengths; see [dashboards.md](dashboards.md#contig-compatibility).
