FROM python:3.13.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    UV_PROJECT_ENVIRONMENT=/opt/snp-pipeline-venv \
    SNP_PIPELINE_IN_CONTAINER=1 \
    SNP_PIPELINE_WORKSPACE=/workspace \
    PATH=/root/.cargo/bin:${PATH}

WORKDIR /workspace

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        ca-certificates \
        bcftools \
        curl \
        freebayes \
        git \
        openjdk-21-jre-headless \
        samtools \
        tabix \
        unzip \
        build-essential \
        pkg-config \
        libssl-dev \
    && rm -rf /var/lib/apt/lists/*

ARG GATK_VERSION=4.6.2.0
ARG GLNEXUS_VERSION=1.4.1

RUN curl -fL -o /tmp/gatk.zip \
        https://github.com/broadinstitute/gatk/releases/download/${GATK_VERSION}/gatk-${GATK_VERSION}.zip \
    && unzip -q /tmp/gatk.zip -d /opt \
    && ln -s /opt/gatk-${GATK_VERSION}/gatk /usr/local/bin/gatk \
    && rm -f /tmp/gatk.zip \
    && gatk --version

RUN curl -fL -o /usr/local/bin/glnexus_cli \
        https://github.com/dnanexus-rnd/GLnexus/releases/download/v${GLNEXUS_VERSION}/glnexus_cli \
    && chmod +x /usr/local/bin/glnexus_cli \
    && glnexus_cli --help >/dev/null

RUN curl https://sh.rustup.rs -sSf | sh -s -- -y --profile minimal \
    && rustc --version \
    && cargo --version

RUN pip install --no-cache-dir uv

COPY pyproject.toml uv.lock README.md /opt/snp-pipeline/
RUN cd /opt/snp-pipeline \
    && uv sync --frozen --no-install-project \
    && rm -rf /root/.cache/uv

COPY scripts/container-entrypoint.sh /usr/local/bin/snp-pipeline-entrypoint

ENTRYPOINT ["snp-pipeline-entrypoint"]
CMD ["tail", "-f", "/dev/null"]
