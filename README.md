# snp-caller-benchmark

A toolkit for benchmarking germline SNP/INDEL callers — FreeBayes, GATK,
DeepVariant + GLnexus and `pop_var_caller` — against truth callsets and
against each other.

This repository holds the **tooling**: caller adapters behind one I/O
contract, metric computation, canonical table builders, and read-only Marimo
dashboards. It holds no data and no study. A specific analysis lives in its
own project and imports this one.

## What it gives you

- **One interface for every caller** (`design/common_caller_interface.md`).
  Each run produces a fixed bundle — normalized VCF, run metadata, effective
  config, command, logs, resource telemetry, exit status — so runs are
  comparable and auditable whichever caller produced them.
- **Metrics with stated semantics**: truth-based accuracy through hap.py,
  Mendelian consistency, repeatability across replicates, coverage
  robustness, and cohort concordance where there is no absolute truth.
- **Canonical tables**, versioned and with machine-readable sidecars.
  Dashboards read those tables and nothing else.
- **SSR genotyping with HipSTR** (`snp_pipeline.hipstr_loci`, `.hipstr`,
  `.hipstr_matrix`) over the loci `pvc dev type-regions` types, from
  HipSTR's own image pinned by digest, for a locus-by-locus SSR comparison. HipSTR is
  not a SNP caller: it stays out of the caller interface and the SNP tables.
  `config/hipstr_ssr_genotyping.example.yaml` documents every setting.
- **An SSR benchmark** (`snp_pipeline.ssr_benchmark`, `marimo/ssr_dashboard.py`):
  each locus's length genotype from HipSTR and from every small-variant
  caller, by one stated overlap rule (`snp_pipeline.ssr_genotypes`), against
  the truth, across coverages and between tools, plus hap.py accuracy split
  by typed-region stratum. `config/ssr_benchmark.example.yaml` documents it.

## Starting a study

A study is its own repository: its run configurations, the launchers that pin
its samples and regions, its data and its results. It sits beside a checkout of
this toolkit that is named exactly `snp_caller_benchmark`, and depends on it as
an editable path dependency:

```text
<parent>/
  snp_caller_benchmark/   this toolkit
  <study>/                your study
```

The name and the place are part of the contract: the study's `pyproject.toml`
and `uv.lock` name the toolkit as `../snp_caller_benchmark`, and the
development container mounts the toolkit at `/snp_caller_benchmark` so that
path also resolves from `/workspace`. With any other name the container's
`uv sync --frozen` fails. (A symlink named `snp_caller_benchmark` works, as
long as the toolkit's scripts are run through it.)

What you need first: git, [uv](https://docs.astral.sh/uv/), podman, and a
Python 3 to run the helper; the full list is
[docs/requirements.md](docs/requirements.md). The toolkit repository is
private: the machine needs read access to clone it.

1. **Clone the toolkit** under its required name, in the directory that will
   hold both it and the study:

   ```bash
   git clone <toolkit repository URL> snp_caller_benchmark
   ```

2. **Make the study** from the toolkit's template (`templates/study/`):

   ```bash
   snp_caller_benchmark/scripts/new_study.sh my_study
   cd my_study
   git init
   ```

   The helper refuses a directory that exists and is not empty, a name that
   cannot be a Python project name, and a target that would not sit beside
   this toolkit under its name; it then writes `pyproject.toml` (the editable
   dependency and the toolkit's Python pin, `==3.13.12`), `.python-version`,
   a `.gitignore` for `source/`, `data/`, `results/`, `config/*.local.yaml`
   and the environment, `config/intervals.manifest.yaml` (empty),
   `config/machine.local.yaml` (a copy of
   [`config/machine.example.yaml`](config/machine.example.yaml)), README and
   CLAUDE stubs and an empty `scripts/`, and prints these steps.
   `python -m snp_pipeline.new_study` is the same helper.

3. **Lock and install** the study's environment. The first lock needs the
   network (or a uv cache that holds every package):

   ```bash
   uv lock
   uv sync --extra dev
   ```

4. **Describe this machine** in `config/machine.local.yaml` (next section):
   where its references, datasets and region files are. Delete what the study
   does not use; every input it declares must exist.

5. **Pin the region files** the study measures in
   `config/intervals.manifest.yaml`: each one's SHA-256 and extent
   ([docs/input_preparation.md](docs/input_preparation.md#region-files-and-their-pins)).

6. **Check** the configuration:

   ```bash
   uv run python -m snp_pipeline.project_config --check
   ```

   It prints what the machine declares and `OK: ...`, or `ERROR [<code>]
   <what to do>` and a non-zero exit.

7. **Commit**, `uv.lock` included: the development container's entrypoint
   installs the study's environment from it.

   ```bash
   git add -A
   git commit -m "Start the study"
   ```

8. **Start the development container** from the study root
   ([docs/container.md](docs/container.md)):

   ```bash
   SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/container.sh up
   ```

Then copy the example run config of each workflow the study runs from the
toolkit's `config/*.example.yaml` into the study's `config/`, and follow
[docs/](docs/README.md).

### Adding the toolkit to an existing project

For a project not made from the template: set `requires-python =
"==3.13.12"` in its `pyproject.toml` (uv refuses an editable path dependency
whose Python pin the project does not satisfy), write `3.13.12` to
`.python-version` (older uv versions find no interpreter for `==3.13.12`
without it), then, from the project root:

```bash
uv add --editable ../snp_caller_benchmark
```

and create `config/machine.local.yaml` and `config/intervals.manifest.yaml`
as in steps 4 and 5.

## Setting up a machine

Each machine keeps its reads, references, region files and results in its own
places, and declares them in the study's `config/machine.local.yaml`, which
git does not carry. From a study's root:

```bash
cp ../snp_caller_benchmark/config/machine.example.yaml config/machine.local.yaml
$EDITOR config/machine.local.yaml
uv run python -m snp_pipeline.project_config --check
```

There is deliberately no default layout. Reads, references, region files and
results live in different places on different machines, so the project asks
rather than guesses; a missing configuration is an error that says what to do.
`SNP_PIPELINE_CONFIG` names a configuration elsewhere.

The configuration has `roots` (`source`, `data`, `results`, which `${source}`,
`${data}` and `${results}` expand to), `references` (each a `fasta`, optional
`fai` and `vcfeval_sdf`, and an optional `repeat_catalog`, the tandem-repeat
catalog pop_var_caller reads, which the toolkit builds
([callers.md](docs/callers.md#the-repeat-catalog))), `intervals` (region files by
name), `datasets` (per-sample files and path `templates`), an optional
`container` section of what the development container mounts, an optional
`execution` section, the budget of threads and memory managed caller runs
share ([callers.md](docs/callers.md#caller-slots)), and an optional
`stratification_sources` section, releases of stratification BEDs by their
hap.py-format index
([input_preparation.md](docs/input_preparation.md#stratification-sets)).
`config/machine.example.yaml` explains every key. `--check` verifies that
every declared input exists, that every region file the manifest pins and
the configuration names under `intervals` still has the checksum and extent
`config/intervals.manifest.yaml` records, that every stratification index
reads and lists only files that exist, and that the container section can
be mounted; it also prints the execution totals and where each came from.

## Documentation

How each workflow runs -- commands, inputs, outputs, order of steps -- is in
[docs/](docs/README.md):

- [requirements](docs/requirements.md): external programs, images, versions,
  and where the datasets come from
- [the development container](docs/container.md) and
  [running a caller](docs/callers.md)
- [downloads](docs/downloads.md) and [preparing inputs](docs/input_preparation.md)
- [GIAB coverage benchmark](docs/giab_coverage_benchmark.md),
  [Mendelian consistency](docs/mendelian.md),
  [trio summary](docs/trio_summary.md),
  [repeatability](docs/repeatability.md),
  [SSR genotyping with HipSTR](docs/ssr_hipstr.md),
  [caller-version comparison](docs/caller_version_comparison.md),
  [INDEL error traces](docs/indel_error_trace.md)
- [population benchmark](docs/population.md), with its rebuild order and
  renormalization, and the [regional imputation inputs](docs/regional_imputation_inputs.md)
- [dashboards](docs/dashboards.md), their HTML exports and the export audit

The contracts behind them are in `design/`:
[`design_principles.md`](design/design_principles.md) and
[`common_caller_interface.md`](design/common_caller_interface.md).

## Development

```bash
uv run --extra dev pytest        # the suite runs with no data present
uv run --extra dev ruff check .
```

That the tests pass on an empty tree is the contract: a toolkit that needs
one machine's files is not a toolkit. `tests/test_no_machine_paths.py` fails,
naming file and line, if a machine's path (`/home/...`, `/media/...`,
`/mnt/...`, `/Users/...`, `C:\Users\...`, `~/devel/...`) is written back into
`src/`, `scripts/`, `marimo/`, `templates/` or the example configurations, which use
`/path/to/...` placeholders. Locations come from the machine configuration or
from required arguments; none has a machine's path as its default.

The tests that build and read tiny alignments of their own (the single-pass
drawing, coverage measurement) need samtools, and are skipped where it is not
on PATH. Where it must be -- the development container, CI -- set
`SNP_PIPELINE_REQUIRE_TOOLS=1`, and a missing samtools fails them instead:

```bash
SNP_PIPELINE_REQUIRE_TOOLS=1 uv run --extra dev pytest
```

Real caller runs need the Podman image, which carries samtools, bcftools,
freebayes, GATK, GLnexus and Rust, and is started from the study that owns the
run; see [docs/container.md](docs/container.md).
