# CLAUDE.md

Guidance for Claude Code in this study.

## What this is

A **study**, not a toolkit: the configurations, plans, pinned launchers and
data of one benchmark of germline SNP/INDEL callers. The tooling it runs lives
in `snp-caller-benchmark`, the checkout beside it at `../snp_caller_benchmark`,
declared as an editable dependency in `pyproject.toml`. How each workflow runs
is documented there, in `README.md` and `docs/`.

## Where a change belongs

If it would help another study, it goes in `snp-caller-benchmark`, with a test
that passes on an empty tree. If it only makes sense for these samples, these
regions or these callers, it stays here. Scripts here are thin launchers that
pin this study's *what*; the *how* is the toolkit's.

## Setting up a machine

```bash
cp ../snp_caller_benchmark/config/machine.example.yaml config/machine.local.yaml
$EDITOR config/machine.local.yaml
uv run python -m snp_pipeline.project_config --check
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/container.sh up
```

`config/machine.local.yaml` is gitignored. There is deliberately no default: a
missing configuration is an error that says what to do.

## Layout

- `config/` -- run configurations, and `intervals.manifest.yaml`, which pins
  each region file's checksum and extent. A checksum that stops matching is a
  different experiment, not a corrected one.
- `scripts/` -- only the launchers that pin this study's invariants.
- `source/` (inputs, read-only), `data/` (derived), `results/` -- gitignored.
