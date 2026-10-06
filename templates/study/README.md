# {{study_name}}

A germline SNP/INDEL caller benchmark study.

The tooling lives in [`snp-caller-benchmark`](../snp_caller_benchmark), the
toolkit checkout beside this study, declared here as an editable dependency.
How each workflow runs -- its commands, inputs and outputs -- is the toolkit's
documentation: [`../snp_caller_benchmark/docs/`](../snp_caller_benchmark/docs/README.md).
This repository carries what makes this study *this* study: its run
configurations, its pinned launchers, its plans, and where its data and
results are.

## Setup

```bash
uv sync --extra dev
$EDITOR config/machine.local.yaml     # this machine's references, datasets, regions
uv run python -m snp_pipeline.project_config --check
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/container.sh up
```

`config/machine.local.yaml` is gitignored: start it from the toolkit's
`config/machine.example.yaml` on each machine.

## Layout

- `config/` -- this study's run configurations, and
  `intervals.manifest.yaml`, which pins each region file's checksum and extent.
- `scripts/` -- launchers that pin this study's invariants (which samples,
  regions and coverages). Generic tooling belongs in the toolkit.
- `source/` (inputs, read-only), `data/` (derived), `results/` -- gitignored,
  never committed.
