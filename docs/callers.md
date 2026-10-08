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

Managed runs started from the same study root are serialized by
`results/.caller_execution.lock`, relative to the working directory; runs from
another study, or another working directory, do not wait on it. A manifest
with `runtime.execution_lock: false` runs without it, beside other runs, and
its `run_metadata.json` records `execution_lock.skipped: true`. Its wall time
was measured with other runs competing for the machine. The coverage runner
writes that key with `--no-execution-lock`.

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

The HipSTR loci build (`type-regions`) and the INDEL error trace
(`call-from-psps --explain-loci`, `inspect-psp`) use subcommands the current
branch does not have. Both ask the binary's `--help` first and refuse
(`HIPSTR_LOCI_CALLER_CLI_UNSUPPORTED`, `TRACE_CALLER_CLI_UNSUPPORTED`) before
running anything.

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
configuration, read only by the HipSTR loci build ([ssr_hipstr.md](ssr_hipstr.md)).
That build is parked: it needs pop_var_caller's `type-regions`, which the
current branch does not have.

## Checking contig compatibility

Before a run, the contig compatibility page shows whether a manifest's
reference index, alignment header, BED and truth VCF agree on contig names and
lengths; see [dashboards.md](dashboards.md#contig-compatibility).
