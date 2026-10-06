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
study's `config/manifests/` (gitignored by the study template).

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
and the join_per_sample checkout it mounts, then runs
`python -m snp_pipeline.run_caller` inside it. `--caller` is `freebayes`,
`gatk` or `join_per_sample`; `--caller-arg` (repeatable) adds a
caller-specific argument. DeepVariant is the exception: it is started with
`podman run`, which the container cannot do, so its managed mode runs the
runner on the host with the study's environment -- use `run_deepvariant.sh
--manifest`, below, never `run_caller.sh --caller deepvariant`. Paths in the manifest are relative to the
study root; the caller receives them as `/workspace/<path>`.

The output directory receives the bundle: `raw.vcf.gz`, `normalized.vcf.gz`,
`run_metadata.json`, `effective_config.yaml`, `command.sh`, `stdout.log`,
`stderr.log`, `resource_usage.jsonl` and `exit_status.json`. Exit code 0 is
not enough: the runner validates the VCF and its index and normalizes again
with `bcftools norm`. A manifest's `runtime.existing_output_policy: reuse`
reuses only a complete bundle whose execution fingerprint matches; a changed
parameter is a new run, never a cached one.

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

Runs on one machine are serialized by `results/.caller_execution.lock`.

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

### join_per_sample (pop_var_caller)

Built and run from the join_per_sample_vcfs checkout the container mounts at
`/opt/join_per_sample_vcfs`; its host location is `container.join_repo` in the
machine configuration, with no default. The first run compiles it in release
mode, and a source change in the checkout is picked up by the next run. The
commit recorded as each run's `caller_version` is the checkout's.

```bash
../snp_caller_benchmark/scripts/run_join_per_sample.sh --help
```

Besides managed mode the wrapper has a `run-pipeline` mode (one sample:
psps, then `call-from-psps`) and a `cohort-fit` mode, and passes anything else
to `pop_var_caller` unchanged (raw mode, run in the checkout's directory, so
give it `/workspace/...` paths).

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
the exact reference it calls against. Build one per reference, once (about six
minutes for GRCh38), and declare it as `references.<name>.repeat_catalog` in
the machine configuration. It binds to that reference's contig digests and is
not portable between machines with different references; keep it under the
study's `data/`.

```bash
../snp_caller_benchmark/scripts/run_join_per_sample.sh repeat-catalog \
  --reference /workspace/source/genomes/<reference>.fa \
  --output /workspace/data/repeat_catalogs/<reference>.repeats.parquet
```

Raw mode runs in the checkout's directory, hence the `/workspace/` paths.
`--threads` scans several contigs at once at the cost of memory (one whole
contig per thread); `--force` replaces an existing catalog.

## Checking contig compatibility

Before a run, the contig compatibility page shows whether a manifest's
reference index, alignment header, BED and truth VCF agree on contig names and
lengths; see [dashboards.md](dashboards.md#contig-compatibility).
