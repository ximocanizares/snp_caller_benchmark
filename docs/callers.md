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
([container.md](container.md)): `run_caller.sh` measures the container's image,
then runs `python -m snp_pipeline.run_caller` inside it, which reads each
caller's version there. `--caller` is `freebayes`,
`gatk` or `join_per_sample`; `--caller-arg` (repeatable) adds a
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
| join_per_sample | `inputs.repeat_catalog` (`CALLER_INPUT_MISSING` without it), and optionally `inputs.parameters_file`, a cohort fit; without one the binary's defaults are used. `--caller-arg` options go to `call-from-psps` (e.g. `--refine-genotypes off`) |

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
../snp_caller_benchmark/scripts/run_join_per_sample.sh --manifest config/manifests/manifest.local.yaml \
  --output-dir results/example_run/join_per_sample/<sample>
```

Managed runs started from the same study root are serialized by
`results/.caller_execution.lock`, relative to the working directory; runs from
another study, or another working directory, do not wait on it. Population runs
take the lock of their own `outputs.root` instead
([population.md](population.md#run-the-callers)).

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
(default 1), and runs with no network (`--network=none`): its model is in the
image, its inputs in the mounts. It mounts the input directory read-only, the
output directory writable, each `;`-separated volume of
`SNP_PIPELINE_DEEPVARIANT_EXTRA_VOLUME`, and, when a population stage asks for
DeepVariant's memory, the toolkit's `measure_command.py` read-only:

```bash
../snp_caller_benchmark/scripts/run_deepvariant.sh \
  source results/deepvariant WGS ref.fa sample.bam sample.vcf.gz sample.g.vcf.gz \
  --num_shards=1
```

### join_per_sample (pop_var_caller)

The image's `pvc`, compiled from one pop_var_caller commit
([container.md](container.md#pop_var_caller)). The commit recorded as each
run's `caller_version` is the one the image recorded when it compiled it; no
checkout is mounted or built.

```bash
../snp_caller_benchmark/scripts/run_join_per_sample.sh --help
```

Besides managed mode the wrapper has a `run-pipeline` mode (one sample:
`generate-psps`, then `call-from-psps`, with `--parameters` or `--defaults`;
options it does not know go to `call-from-psps`), a `cohort-fit` mode
(`generate-psps` for every alignment, then `estimate-parameters`), and passes
anything else to `pvc` unchanged (raw mode, run in the container's
`/workspace`, so give it `/workspace/...` paths).

A population run calls pvc in three steps, its psp mode: `generate-psps` per
sample, `estimate-parameters` once for the cohort, and `call-from-psps` with
the fitted parameters ([population.md](population.md#run-the-callers)). The run
config's `callers.join_per_sample.call_args` go to `call-from-psps` alone;
`["--refine-genotypes", "off"]` there turns off pvc's neighbour-evidence
pass, which the VCF header's `##neighbourEvidence=` line then reports as not
run.

The no-DUST and no-BAQ ablations (`join_per_sample_no_dust`,
`join_per_sample_no_dust_no_baq`) were retired on 2026-09-15: the rewritten
caller exposes no flag that disables BAQ or the complexity filter. Results
written under those labels stay readable; the dashboards still name them.

### GLnexus

Used by the population DeepVariant + GLnexus runner, inside the container:

```bash
../snp_caller_benchmark/scripts/run_glnexus.sh --config DeepVariant --bed <regions.bed> \
  --list <gvcfs.list> --output-bcf <cohort.bcf> --output-vcf <raw.vcf.gz> --threads 4
```

## The repeat catalog

join_per_sample segments the genome against a tandem-repeat catalog built from
the exact reference it calls against. Build one per reference, once (under two
minutes for GRCh38 at the default `--threads 1`), and declare it as `references.<name>.repeat_catalog` in
the machine configuration. It binds to that reference's contig digests and is
not portable between machines with different references; keep it under the
study's `data/`.

```bash
mkdir -p data/repeat_catalogs    # create the output directory first
../snp_caller_benchmark/scripts/run_join_per_sample.sh repeat-catalog \
  --reference /workspace/source/genomes/<reference>.fa \
  --output /workspace/data/repeat_catalogs/<reference>.repeats.parquet
```

The paths are the container's, as in every raw-mode call.
`--threads` scans several contigs at once at the cost of memory (one whole
contig per thread); `--force` replaces an existing catalog.

## Checking contig compatibility

Before a run, the contig compatibility page shows whether a manifest's
reference index, alignment header, BED and truth VCF agree on contig names and
lengths; see [dashboards.md](dashboards.md#contig-compatibility).
