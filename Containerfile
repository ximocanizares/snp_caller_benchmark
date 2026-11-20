# The development image. Everything it installs is pinned so that building it
# again -- months later, on another machine -- installs the same versions:
#
# - the base images by digest, not by tag;
# - the Debian packages from snapshot.debian.org at the date the base image was
#   built from, each named at its exact version;
# - GATK and GLnexus checked against their SHA-256 after download;
# - uv by version and wheel hash;
# - the Python environment from this toolkit's uv.lock, installed here, so a
#   container need not install anything when it starts (see the entrypoint);
# - pop_var_caller (`pvc`) compiled from one commit of its public repository.
#
# docs/container.md says how to move any of these pins.

ARG PYTHON_IMAGE=docker.io/library/python:3.13.12-slim@sha256:f1927c75e81efd1e091dbd64b6c0ecaa5630b38635a3d1c04034ac636e1f94c8
ARG RUST_IMAGE=docker.io/library/rust:1.98-bookworm@sha256:93ce27a88655056a51dbdd8f5f2d7ddc071c7b0070fb288a37b5a285fc83971e
# The pop_var_caller commit `pvc` is built from: a full commit id, never a
# branch or a tag, which can move. `--build-arg PVC_COMMIT=<id>` builds another.
ARG PVC_COMMIT=0895962738bcb6be9283c7fccd617600d0436d27
ARG PVC_REPOSITORY=https://github.com/JoseBlanca/pop_var_caller

# The Rust toolchain pop_var_caller's rust-toolchain.toml pins, with the
# components it lists. rustup would otherwise install it the first time cargo
# runs in a checkout, which needs the network.
FROM ${RUST_IMAGE} AS rust-toolchain
ARG RUST_TOOLCHAIN=1.98.0
RUN rustup toolchain install "${RUST_TOOLCHAIN}" --profile minimal --component rustfmt,clippy \
        --no-self-update \
    && rustup default "${RUST_TOOLCHAIN}" \
    && if [ "${RUST_VERSION}" != "${RUST_TOOLCHAIN}" ]; then \
           rustup toolchain uninstall "${RUST_VERSION}"; \
       fi \
    && rustc --version \
    && cargo --version

# RUN is /bin/sh: podman's default image format (OCI) ignores SHELL.
#
# pop_var_caller's allocator (mimalloc, compiled by cc) embeds __DATE__ and
# __TIME__, so two builds of one commit would differ. SOURCE_DATE_EPOCH, which
# the compiler reads for those, is the commit's own date: fixed by the commit,
# and the conventional value for it. The commit git checked out is written
# beside the binary; the final stage compares it with the label.
FROM rust-toolchain AS pvc-build
ARG PVC_COMMIT
ARG PVC_REPOSITORY
WORKDIR /src/pop_var_caller
RUN printf '%s' "${PVC_COMMIT}" | grep -Eqx '[0-9a-f]{40}' \
        || { echo "PVC_COMMIT must be a full 40-character commit id, got '${PVC_COMMIT}'" >&2; \
             exit 1; } \
    && git init --quiet . \
    && git fetch --quiet --depth 1 "${PVC_REPOSITORY}" "${PVC_COMMIT}" \
    && git checkout --quiet FETCH_HEAD \
    && [ "$(git rev-parse HEAD)" = "${PVC_COMMIT}" ] \
    && git rev-parse HEAD > pvc-commit \
    && SOURCE_DATE_EPOCH="$(git log -1 --format=%ct)" \
    && export SOURCE_DATE_EPOCH \
    && cargo build --release --locked --bin pvc \
    && target/release/pvc --version

FROM ${PYTHON_IMAGE}
ARG PVC_COMMIT
ARG PVC_REPOSITORY

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    UV_PROJECT_ENVIRONMENT=/opt/snp-pipeline-venv \
    UV_PYTHON_DOWNLOADS=never \
    SNP_PIPELINE_IN_CONTAINER=1 \
    SNP_PIPELINE_WORKSPACE=/workspace \
    RUSTUP_HOME=/usr/local/rustup \
    CARGO_HOME=/usr/local/cargo \
    PATH=/usr/local/cargo/bin:${PATH}

WORKDIR /workspace

# The archive as it was when the base image was built (its own
# /etc/apt/sources.list.d/debian.sources names this snapshot). A snapshot's
# Release files are past their Valid-Until date, which apt must be told to
# accept; their signatures are still checked.
ARG DEBIAN_SNAPSHOT=20260406T000000Z
RUN printf '%s\n' \
        'Types: deb' \
        "URIs: https://snapshot.debian.org/archive/debian/${DEBIAN_SNAPSHOT}" \
        'Suites: trixie trixie-updates' \
        'Components: main' \
        'Signed-By: /usr/share/keyrings/debian-archive-keyring.pgp' \
        '' \
        'Types: deb' \
        "URIs: https://snapshot.debian.org/archive/debian-security/${DEBIAN_SNAPSHOT}" \
        'Suites: trixie-security' \
        'Components: main' \
        'Signed-By: /usr/share/keyrings/debian-archive-keyring.pgp' \
        > /etc/apt/sources.list.d/debian.sources \
    && echo 'Acquire::Check-Valid-Until "false";' > /etc/apt/apt.conf.d/99snapshot \
    && apt-get update \
    && apt-get install -y --no-install-recommends \
        bcftools=1.21-1 \
        build-essential=12.12 \
        ca-certificates=20250419 \
        curl=8.14.1-2+deb13u2 \
        freebayes=1.3.9-1 \
        git=1:2.47.3-0+deb13u1 \
        libssl-dev=3.5.5-1~deb13u1 \
        minimap2=2.27+dfsg-1+b3 \
        openjdk-21-jre-headless=21.0.10+7-1~deb13u1 \
        pkg-config=1.8.1-4 \
        samtools=1.21-1 \
        tabix=1.21+ds-1 \
        time=1.9-0.2 \
        unzip=6.0-29 \
    && rm -rf /var/lib/apt/lists/*

ARG GATK_VERSION=4.6.2.0
ARG GATK_SHA256=32d2f90bf13fcb3a8ac765bb2cb8ec1fc9a6cc447055d0156bd1db2092d4e3e8
RUN curl -fsSL -o /tmp/gatk.zip \
        "https://github.com/broadinstitute/gatk/releases/download/${GATK_VERSION}/gatk-${GATK_VERSION}.zip" \
    && echo "${GATK_SHA256}  /tmp/gatk.zip" | sha256sum --check --strict - \
    && unzip -q /tmp/gatk.zip -d /opt \
    && ln -s "/opt/gatk-${GATK_VERSION}/gatk" /usr/local/bin/gatk \
    && rm -f /tmp/gatk.zip \
    && gatk --version

ARG GLNEXUS_VERSION=1.4.1
ARG GLNEXUS_SHA256=e77e4fdb611a7c88eb23a9df96b6d46468c80d0e7153c6f40a0db4b4cadec24c
RUN curl -fsSL -o /usr/local/bin/glnexus_cli \
        "https://github.com/dnanexus-rnd/GLnexus/releases/download/v${GLNEXUS_VERSION}/glnexus_cli" \
    && echo "${GLNEXUS_SHA256}  /usr/local/bin/glnexus_cli" | sha256sum --check --strict - \
    && chmod +x /usr/local/bin/glnexus_cli \
    && glnexus_cli --help >/dev/null

ARG UV_VERSION=0.13.7
ARG UV_WHEEL_SHA256=2c9bdc4a872b60a93c5f26c0791089ea11585a4f9d3b3c017d78eb8487505e25
RUN echo "uv==${UV_VERSION} --hash=sha256:${UV_WHEEL_SHA256}" > /tmp/uv-requirements.txt \
    && pip install --no-cache-dir --root-user-action=ignore --require-hashes \
        --only-binary=:all: -r /tmp/uv-requirements.txt \
    && rm -f /tmp/uv-requirements.txt \
    && uv --version

# Kept until the join_per_sample adapter runs `pvc` instead of `cargo run` in
# the checkout mounted at /opt/join_per_sample_vcfs; then the toolchain and
# the build packages above can go.
# RUSTUP_HOME and CARGO_HOME are /usr/local/{rustup,cargo}, as in the Rust
# image, not /root: Debian's /etc/profile resets PATH in a login shell, and
# the adapter starts cargo through `bash -lc`, so profile.d puts it back.
COPY --from=rust-toolchain /usr/local/rustup /usr/local/rustup
COPY --from=rust-toolchain /usr/local/cargo /usr/local/cargo
RUN echo 'export PATH="/usr/local/cargo/bin:${PATH}"' > /etc/profile.d/cargo.sh \
    && bash -lc 'rustup show active-toolchain && cargo --version'

COPY --from=pvc-build /src/pop_var_caller/target/release/pvc /usr/local/bin/pvc
COPY --from=pvc-build /src/pop_var_caller/pvc-commit /usr/local/share/snp-caller-benchmark/pvc-commit
LABEL snp-caller-benchmark.pvc-commit="${PVC_COMMIT}" \
      snp-caller-benchmark.pvc-repository="${PVC_REPOSITORY}"

# The toolkit's locked environment, then the toolkit itself, editable, at
# /snp_caller_benchmark: where container.sh mounts the checkout beside the
# study, so the code that runs is the mounted checkout's. Building that
# editable install fetches a build backend (hatchling); UV_EXCLUDE_NEWER holds
# it to what PyPI served on that date. The lock decides everything else.
COPY pyproject.toml uv.lock README.md /snp_caller_benchmark/
RUN cd /snp_caller_benchmark \
    && uv sync --frozen --no-install-project \
    && rm -rf /root/.cache/uv
COPY src /snp_caller_benchmark/src
RUN cd /snp_caller_benchmark \
    && UV_EXCLUDE_NEWER=2026-11-05T00:00:00Z uv sync --frozen \
    && rm -rf /root/.cache/uv \
    && /opt/snp-pipeline-venv/bin/python -c 'import snp_pipeline'

COPY scripts/container-entrypoint.sh /usr/local/bin/snp-pipeline-entrypoint

# What the image must hold, checked on every build: the pop_var_caller it
# labels is the one it compiled; a login shell finds the tools; GNU time, which
# measures each caller's memory, reports a small program as small (under 5 MiB,
# in KiB); the toolkit imports; and the entrypoint starts a container that does
# not sync.
RUN recorded="$(cat /usr/local/share/snp-caller-benchmark/pvc-commit)" \
    && { [ "${recorded}" = "${PVC_COMMIT}" ] \
         || { echo "pvc was compiled from ${recorded}, but the label says '${PVC_COMMIT}'" >&2; \
              exit 1; }; } \
    && bash -lc 'command -v cargo && command -v pvc && command -v minimap2 && command -v gatk' \
    && pvc --version \
    && minimap2 --version \
    && /usr/bin/time -f %M -o /tmp/time-check true \
    && [ "$(tail -n 1 /tmp/time-check)" -lt 5120 ] \
    && rm -f /tmp/time-check \
    && /opt/snp-pipeline-venv/bin/python -c 'import snp_pipeline' \
    && UV_NO_SYNC=1 snp-pipeline-entrypoint true

# Process 1, `tail -f /dev/null`, ignores SIGTERM: podman would wait ten
# seconds before killing every container it stops or removes.
STOPSIGNAL SIGKILL
ENTRYPOINT ["snp-pipeline-entrypoint"]
CMD ["tail", "-f", "/dev/null"]
