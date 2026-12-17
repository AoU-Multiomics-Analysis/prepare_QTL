# syntax=docker/dockerfile:1
FROM mambaorg/micromamba:2.8.1@sha256:fb18405d6004af757a38ec498a078240b4fd5549146990a484c28bb7e78aace4

RUN micromamba install -y -n base --override-channels --strict-channel-priority \
        -c conda-forge -c bioconda \
        python=3.11.13 numpy=1.26.4 scipy=1.13.1 \
        pysam=0.23.3 samtools=1.22.1 bcftools=1.22 htslib=1.22.1 bedtools=2.31.1 which=2.23 \
    && micromamba clean --all --yes

# Keep tools and plugins available if Cromwell replaces the entrypoint.
ENV PATH="/opt/conda/bin:${PATH}" BCFTOOLS_PLUGINS="/opt/conda/libexec/bcftools" \
    OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
ENTRYPOINT []
SHELL ["/bin/bash", "-o", "pipefail", "-c"]

# Use root only to install the checked source archive.
USER root

# This phASER 1.2.0 revision uses the Python 3 BAM mapper for SNPs.
ARG PHASER_COMMIT=aa1f8ec5fe1cc676e37cfa6f6a0bce6b09070301
ADD https://codeload.github.com/secastel/phaser/tar.gz/${PHASER_COMMIT} /tmp/phaser.tar.gz
RUN echo 'f3723b8dcb712c565537d4c50010486a6ffcda92e3f97ef44e7976075a96867c  /tmp/phaser.tar.gz' | sha256sum -c - \
    && mkdir -p /opt/phaser \
    && tar -xzf /tmp/phaser.tar.gz -C /opt/phaser --strip-components=1 \
        "phaser-${PHASER_COMMIT}/phaser" "phaser-${PHASER_COMMIT}/LICENSE"

USER $MAMBA_USER
RUN which samtools bcftools tabix bgzip bedtools gunzip \
    && bcftools plugin -l | grep -Fx split \
    && python3 /opt/phaser/phaser/phaser.py --help > /dev/null

COPY --chmod=0644 *.py /opt/phaser/
