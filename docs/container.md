# The development container

Real caller runs go inside one Podman container, `snp-pipeline-dev`, built
from this repository's `Containerfile`. It carries Python 3.13.12 with the
toolkit's locked environment, samtools, bcftools, tabix, freebayes, minimap2,
GATK (with OpenJDK 21), GLnexus, `pvc` (pop_var_caller, compiled from one
commit), which join_per_sample runs, and a Rust toolchain no adapter uses any
more. DeepVariant, hap.py and
HipSTR are not in it: they run from their own images, started on the host (see
[requirements.md](requirements.md)). Every version in it is pinned; see
[The image](#the-image).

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
| `container.join_repo` | `/opt/join_per_sample_vcfs` | a join_per_sample_vcfs checkout; join_per_sample runs the image's `pvc` instead, but the indel-error trace and the HipSTR locus panel still run that checkout's build |
| each `container.data_mounts.<name>.root` | the same path, read-only | data disks the study's paths point into |
| each `container.data_mounts.<name>.writable` entry | the same path, read-write | outputs carved out of a data disk; created on `up` |

Everything after the first two comes from the study's
`config/machine.local.yaml`, section `container` (see
[`config/machine.example.yaml`](../config/machine.example.yaml)). Nothing is
mounted by default; a declared path that is absent is an error naming its key.
To see what `up` would mount, from the study root:

```bash
uv run python -m snp_pipeline.project_config --container-mounts
```

`up` reads that section with the study's own interpreter (`.venv/bin/python`,
or `SNP_PIPELINE_HOST_PYTHON`), so run `uv sync` in the study first. It reuses
an existing container only if that container mounts exactly what `up` would
create now; otherwise it refuses, and you run `down`, then `up`.

**Without `SNP_PIPELINE_WORKSPACE_ROOT`, `up` mounts the toolkit at
`/workspace`.** Every caller then receives `/workspace/<path>` for files that
are not there, and the error names the file, not the mount.

When the container starts, its entrypoint runs `uv sync --frozen` in
`/workspace`, against the study's `uv.lock`. A workspace without both
`pyproject.toml` and `uv.lock` is not synced; commit the lock, so every
machine's container installs the same environment. That sync downloads
whatever the study's lock pins differently from the toolkit's, so it needs the
network; a container started with `UV_NO_SYNC` set skips it (see
[A container for one job](#a-container-for-one-job)).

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
`/opt/snp-pipeline-venv`, and the toolkit itself into it as an editable
install at `/snp_caller_benchmark`, where `up` mounts the checkout: the code
that runs is the mounted checkout's. The study's lock is applied when the
container starts, unless `UV_NO_SYNC` is set.

It is labelled `org.opencontainers.image.revision` with this checkout's HEAD
and `snp-caller-benchmark.tree-dirty` with whether tracked files differed from
it, so the image id a run records leads back to a commit. Rebuild it after
changing the `Containerfile` or the toolkit's dependencies.

### What is pinned

Building the image again, on another machine or months later, installs the
same versions. Each pin is a build argument or a line in the `Containerfile`:

| What | Pinned by | To move it |
| --- | --- | --- |
| Base image (Python 3.13.12, Debian 13) | digest, `PYTHON_IMAGE` | a new digest, together with `DEBIAN_SNAPSHOT` and the package versions |
| Debian packages | `snapshot.debian.org` at `DEBIAN_SNAPSHOT` (the date the base image was built from), and each package at its exact version | a new snapshot date; then the versions it serves (`apt-cache policy <package>` in a container using it) |
| GATK | `GATK_VERSION` and the zip's SHA-256, `GATK_SHA256` | both, from a download you check |
| GLnexus | `GLNEXUS_VERSION` and `glnexus_cli`'s SHA-256, `GLNEXUS_SHA256` | both |
| uv | `UV_VERSION` and its wheel's SHA-256 on PyPI, `UV_WHEEL_SHA256` | both |
| Python packages | this toolkit's `uv.lock`; the build backend of the toolkit's own editable install by `UV_EXCLUDE_NEWER` | relock; a new date |
| Rust toolchain | `RUST_TOOLCHAIN`, the one pop_var_caller's `rust-toolchain.toml` names, on a builder image pinned by digest (`RUST_IMAGE`) | with that file |
| pop_var_caller | `PVC_COMMIT`, a full commit id of `PVC_REPOSITORY` | `--build-arg PVC_COMMIT=<commit>` |

The Debian packages come from the archive as it was on one date, so a version
the main mirrors have since replaced still installs, and apt refuses any other
version than the one named. `apt-get update` in the image keeps reading that
snapshot.

### pop_var_caller

`pvc` is compiled in a separate build stage from a commit of
`https://github.com/JoseBlanca/pop_var_caller`, fetched by its id, and only the
binary is copied into the image, at `/usr/local/bin/pvc`. The commit is a build
argument; a branch or tag name is refused, since it can move:

```bash
podman build --build-arg PVC_COMMIT=<commit> -t <image> -f Containerfile .
```

`build` builds the default, `PVC_COMMIT` in the `Containerfile`. The image
records the commit in its labels:

```bash
podman image inspect <image> --format '{{ index .Labels "snp-caller-benchmark.pvc-commit" }}'
```

pop_var_caller is compiled for x86-64-v3 (its `.cargo/config.toml`), so the
binary needs an x86-64-v3 CPU.

The join_per_sample adapter runs this binary (see
[join_per_sample in the container](#join_per_sample-in-the-container)). The
image still carries the Rust toolchain and the build packages the adapter
used to compile a mounted checkout with; nothing in the toolkit's
join_per_sample path needs them now.

The toolchain lives where the Rust image keeps it, `RUSTUP_HOME=/usr/local/rustup`
and `CARGO_HOME=/usr/local/cargo` (it was under `/root/.cargo` before), with
`/usr/local/cargo/bin` on `PATH`. Debian's `/etc/profile` resets `PATH` in a
login shell, so `/etc/profile.d/cargo.sh` puts it back; the build checks that
a login shell finds cargo.

### Checked on every build

The `Containerfile` stops the build unless the image holds what it says: the
commit git checked out for `pvc` (kept in
`/usr/local/share/snp-caller-benchmark/pvc-commit`) is the `PVC_COMMIT` the
label carries; a login shell finds cargo, `pvc`, minimap2 and GATK; the
toolkit imports from `/opt/snp-pipeline-venv`; and the entrypoint starts with
`UV_NO_SYNC` set. `pvc` is built with `SOURCE_DATE_EPOCH` set to its commit's
date, so two builds of one commit give the same binary.

`tests/test_container_image.py` reads the pins from the `Containerfile`. Its
last tests run a built image and compare what it holds with those pins --
installed Debian versions, GATK, GLnexus, uv, Python, minimap2, the label
against the recorded commit, an offline start, cargo in a login shell. They
are skipped unless `SNP_PIPELINE_TEST_IMAGE` names the image:

```bash
SNP_PIPELINE_TEST_IMAGE=localhost/snp-pipeline:py3.13.12 uv run pytest tests/test_container_image.py
```

## A container for one job

`up` starts one long-lived container per study. A job that runs in a container
of its own -- created, used and removed, possibly thousands of times, with no
network -- starts it with `UV_NO_SYNC` set:

```bash
podman run --rm --network=none --env UV_NO_SYNC=1 \
  --volume "$PWD":/workspace --volume "$PWD"/../snp_caller_benchmark:/snp_caller_benchmark \
  localhost/snp-pipeline:py3.13.12 <command>
```

Then the entrypoint does not sync, and neither does `uv run` inside it (uv
reads the same variable), so starting takes no longer than podman itself and
needs no network. The environment is the image's: the toolkit's `uv.lock`, not
the study's, with the toolkit mounted beside the study as `up` mounts it.
`/opt/snp-pipeline-venv/bin/python` runs it directly. `UV_NO_SYNC` is read as
uv reads it -- `1`, `true`, `yes`, `on`, `y` or `t` skip the sync; `0`,
`false`, `no`, `off`, `n` or `f` do not, in any case -- and any other value,
the empty string included, stops the container before the command runs, as uv
would refuse it in every `uv run`.

`uv run` finds the image's environment only from a uv project: a `/workspace`
with a `pyproject.toml`. Mount anything else there and `uv run python` is the
base image's bare Python, without the toolkit; use
`/opt/snp-pipeline-venv/bin/python` instead. The image also sets
`UV_PYTHON_DOWNLOADS=never`: uv uses the image's Python 3.13.12 and never
fetches another.

The container stops at once: the image's `STOPSIGNAL` is `SIGKILL`, since its
process 1, `tail -f /dev/null`, ignores `SIGTERM` and podman would otherwise
wait ten seconds before killing it. Nothing in the container cleans up on
`SIGTERM` that `SIGKILL` would skip; a job that must stop gracefully is
stopped by its own launcher, not by `podman stop`.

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

## join_per_sample in the container

The adapter, `scripts/run_join_per_sample.sh`, runs the image's `pvc`: through
`podman exec` on the host, directly inside the container. Nothing is compiled
when a run starts, and no checkout needs to be mounted. The commit each run
records as `caller_version` is the one the image recorded when it compiled
`pvc`, read from `/usr/local/share/snp-caller-benchmark/pvc-commit` in the
container the run uses; a run in an image without that file is refused
(`CALLER_VERSION_UNAVAILABLE`). Another pvc is another image: build it with
`--build-arg PVC_COMMIT=<commit>` ([pop_var_caller](#pop_var_caller)).
