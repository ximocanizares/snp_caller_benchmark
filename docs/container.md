# The development container

Real caller runs go inside one Podman container, `snp-pipeline-dev`, built
from this repository's `Containerfile`. It carries Python 3.13.12, samtools,
bcftools, tabix, freebayes, GATK (with OpenJDK 21), GLnexus and a Rust
toolchain for pop_var_caller. DeepVariant, hap.py and HipSTR are not in it:
they run from their own images, started on the host (see
[requirements.md](requirements.md)).

## Starting it

Start it from the study root, naming the study as the workspace:

```bash
SNP_PIPELINE_WORKSPACE_ROOT="$PWD" ../snp_caller_benchmark/scripts/container.sh up
```

`up` builds the image when it is missing, then creates and starts the
container. It mounts:

| Host | Container | Why |
| --- | --- | --- |
| the study (`SNP_PIPELINE_WORKSPACE_ROOT`) | `/workspace` | callers are handed `/workspace/<path>` for every input a manifest names |
| this toolkit | `/snp_caller_benchmark` (`/` + the toolkit directory's name) | the study's lock names the toolkit as `../snp_caller_benchmark`, which must resolve from `/workspace` |
| `container.pop_var_caller_repo` | `/opt/pop_var_caller` | the pop_var_caller checkout whose `target/release/pvc` the callers run |
| each `container.data_mounts.<name>.root` | the same path, read-only | data disks the study's paths point into |
| each `container.data_mounts.<name>.writable` entry | the same path, read-write | outputs carved out of a data disk; created on `up` |

Everything after the first two comes from the study's
`config/machine.local.yaml`, section `container` (see
[`config/machine.example.yaml`](../config/machine.example.yaml)). Nothing is
mounted by default; a declared path that is absent is an error naming its key.
`up` also gives the container the host's own name (`--hostname`), so the
`host` block of a run record made inside it names the machine rather than a
container id (`in_container` says which side ran). To see what `up` would
mount, from the study root:

```bash
uv run python -m snp_pipeline.project_config --container-mounts
```

`up` reads that section with the study's own interpreter (`.venv/bin/python`,
or `SNP_PIPELINE_HOST_PYTHON`), so run `uv sync` in the study first. It reuses
an existing container only if that container mounts exactly what `up` would
create now, under the host's name; otherwise -- a container created before
`up` passed `--hostname` names itself by its id -- it refuses, and you run
`down`, then `up`.

**Without `SNP_PIPELINE_WORKSPACE_ROOT`, `up` mounts the toolkit at
`/workspace`.** Every caller then receives `/workspace/<path>` for files that
are not there, and the error names the file, not the mount.

When the container starts, its entrypoint runs `uv sync --frozen` in
`/workspace`, against the study's `uv.lock`. A workspace without both
`pyproject.toml` and `uv.lock` is not synced; commit the lock, so every
machine's container installs the same environment.

## The other commands

```bash
../snp_caller_benchmark/scripts/container.sh status   # the container and its image
../snp_caller_benchmark/scripts/container.sh exec samtools --version
../snp_caller_benchmark/scripts/container.sh exec bcftools --version
../snp_caller_benchmark/scripts/container.sh exec freebayes --version
../snp_caller_benchmark/scripts/container.sh exec gatk --version
../snp_caller_benchmark/scripts/container.sh shell    # an interactive shell
../snp_caller_benchmark/scripts/container.sh test     # the study's own tests, inside
../snp_caller_benchmark/scripts/container.sh down     # remove the container
../snp_caller_benchmark/scripts/container.sh build    # rebuild the image
```

`exec`, `shell`, `test`, `status` and `down` act on the running container and
need no `SNP_PIPELINE_WORKSPACE_ROOT`. `exec` is `podman exec snp-pipeline-dev`,
in `/workspace`; the documents in this directory write `podman exec
snp-pipeline-dev ...` directly.

## The image

The image is built from this repository's `Containerfile`, with this
repository's root as the build context, whatever the workspace. A study cannot
be the context: its lock names the toolkit as `../snp_caller_benchmark`,
outside it. The image installs what the toolkit's own `uv.lock` pins into
`/opt/snp-pipeline-venv`; the study's lock is applied when the container
starts.

It is labelled `org.opencontainers.image.revision` with this checkout's HEAD
and `snp-caller-benchmark.tree-dirty` with whether tracked files differed from
it, so the image id a run records leads back to a commit. Rebuild it after
changing the `Containerfile` or the toolkit's dependencies.

## Environment overrides

| Variable | Default | Meaning |
| --- | --- | --- |
| `SNP_PIPELINE_WORKSPACE_ROOT` | the toolkit | the study mounted at `/workspace` |
| `SNP_PIPELINE_HOST_PYTHON` | `<workspace>/.venv/bin/python` | the interpreter that reads the machine configuration |
| `SNP_PIPELINE_CONFIG` | `<workspace>/config/machine.local.yaml` | the machine configuration |
| `SNP_PIPELINE_IMAGE` | `localhost/snp-pipeline:py3.13.12` | the image |
| `SNP_PIPELINE_CONTAINER_NAME` | `snp-pipeline-dev` | the container's name |

The variables that once carried one machine's mounts
(`SNP_PIPELINE_1000_GENOMES_ROOT`, `GIAB_DATA_ROOT` and their output roots)
are refused, naming the `container` key that replaced each.

## pop_var_caller in the container

Every pop_var_caller workflow runs `pvc`, the binary built in the checkout at
`/opt/pop_var_caller` (`target/release/pvc`), as it is: nothing builds it on
the way, and a checkout without it, or with a build of an older command line,
is refused before anything runs. Build it after changing the checkout, inside
the container, which has the toolchain:

```bash
podman exec snp-pipeline-dev bash -lc 'cd /opt/pop_var_caller && cargo build --release'
```

Each run records the binary by its sha256 and `--version`, and as
`caller_version` the commit of the checkout the container mounts, as podman
reports it, with whether its tracked files differ from it;
`SNP_PIPELINE_POP_VAR_CALLER_REPO`, if set, must name that same checkout. Do
not rebuild while a run uses the binary: the run fails when it sees the
binary changed.
