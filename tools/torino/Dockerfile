# syntax=docker/dockerfile:1
FROM mambaorg/micromamba:2.8.1@sha256:fb18405d6004af757a38ec498a078240b4fd5549146990a484c28bb7e78aace4

RUN micromamba install -y -n base --override-channels --strict-channel-priority \
        -c conda-forge -c bioconda \
        python=3.11.18 r-base=4.4.3 tar=1.35 gzip=1.15 curl=8.23.0 \
        c-compiler=1.11.0 cxx-compiler=1.11.0 fortran-compiler=1.11.0 make=4.4.1 \
        r-dplyr=1.1.4 r-tibble=3.3.1 r-optparse=1.7.5 r-readr=2.1.5 r-matrix=1.7_6 r-matrixstats=1.5.0 \
        r-rfast=2.1.5.1 r-mixsqp=0.3_54 r-truncnorm=1.0_9 r-trust=0.1_9 r-deconvolver=1.2_1 \
        r-softimpute=1.4_3 r-stringr=1.6.0 r-tidyr=1.3.2 r-ashr=2.2_63 r-magrittr=2.0.5 r-mass=7.3_66 \
        r-data.table=1.18.6.1 r-catools=1.18.5 r-gtools=3.9.5 r-nloptr=2.2.1 r-glmnet=5.0 r-rcpp=1.1.2 \
        r-rcpparmadillo=14.6.0_1 r-mvtnorm=1.4_2 r-quadprog=1.5_8 r-irlba=2.4.1 r-rtsne=0.17 \
        r-uwot=0.2.3 r-rcppparallel=5.1.11_2 r-rhpcblasctl=0.23_42 r-progress=1.2.3 r-pbapply=1.7_2 \
        r-rlang=1.3.0 r-ggplot2=3.5.2 r-ggrepel=0.9.8 r-cowplot=1.2.0 r-plotly=4.11.0 r-reshape2=1.4.5 \
        r-htmlwidgets=1.6.4 \
    && micromamba clean --all --yes

# Cromwell can override the entrypoint. Expose both runtimes on PATH.
ENV PATH="/opt/conda/bin:${PATH}" \
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1 \
    PYTHONUNBUFFERED=1
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# Use explicit source archives. Never resolve GitHub HEAD or install extra R packages.
RUN <<'BASH'
set -eu
export MAKEFLAGS=-j2
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

install_source() {
    repo="$1" commit="$2" digest="$3"
    echo "Installing $repo at $commit"
    curl -fsSL --retry 3 "https://codeload.github.com/$repo/tar.gz/$commit" -o "$work/source.tar.gz"
    printf '%s  %s\n' "$digest" "$work/source.tar.gz" > "$work/source.sha256"
    sha256sum -c "$work/source.sha256"
    mkdir "$work/$commit"
    tar -xzf "$work/source.tar.gz" --strip-components=1 -C "$work/$commit"
    R CMD INSTALL --no-docs --no-help --no-multiarch "$work/$commit"
}

install_source cran/ebnm 51391de130c8caa566643d913d74fdaf79f2d741 \
    a029264eb90f71ead09d3c388247ce738e36c1d7bb89bd692ce97025c6171452
install_source cran/flashier d92514e816005023caf59d4029b8c5d3d248da20 \
    f958a5fd23affb58d2dec4f7a3ee19fbda2de31acb4736c45fe1f87f16a8dca4
install_source cran/wavethresh 3fa5edea7cf8db11845e9c8b1043df6a35685ecd \
    a37172fb0824ce52219a0a6daf86da9ebffefbcc57182079fffd610e85e4457c
install_source DongyueXie/ebpm 588bc9f6da73dcb2baebc3342e11cb2a7150d11b \
    26e12b7e80cc8e4c3dbe29c0b108e3ffd26aad81cc695c48e9951397f71e167a
install_source DongyueXie/vebpm 5a4b464ab1df8c69ccd59c03bb292bf056181f9b \
    e543137e5892f0f1024eca0be45474260555ba48e7c197d40ff0f03d794e740a
# smashrgen imports mr.ash. This commit predates the rename to mr.ashr.
install_source stephenslab/mr.ashr a8d0b230b4a048298c21e3bef79533d93c9ffb84 \
    35a7c3e3ac879c9b8d090f2f158d8f88e517229438282b5f257fb98947e44e0c
install_source stephenslab/smashr e06efa41a3a523833fc0ee743a34cb02da0f26a7 \
    2d6597daf7803f5b5f929c88741c3064ac67fb2570ca2e0543c9edd59822c642
install_source DongyueXie/smashrgen 5aa77e990871e59c8b66dd6a89f56848ca920cc8 \
    84883c428ffcb7038858e2a4ef8ce2eaf60e9ef6d792b183f0d7ea48145a2ed8
install_source stephenslab/fastTopics 5cf9a448b17a7eb8f139cc916e22cb3ad1766b70 \
    223c32790e395ee9806552410ea9f508c609617e999070c3725ca3ed920a20f1
install_source cfbuenabadn/torino b9b430a44bd5f3beb0cd6441b9325e9ef3b88ca2 \
    205c0c1caa8a7b4be1e7cc19a1ac6814a86f6bedd75841f43f9c4da5830e0b3a

Rscript --vanilla -e 'stopifnot(packageVersion("torino") == "0.2.0",
                               packageVersion("mr.ash") == "0.1-88",
                               requireNamespace("torino", quietly = TRUE),
                               requireNamespace("optparse", quietly = TRUE))'
BASH

# Preserve the scripts' 0644 mode and let Docker create a traversable directory.
COPY factorize.py fit_gene.R /opt/torino/
RUN test -x /opt/torino && test -r /opt/torino/factorize.py && test -r /opt/torino/fit_gene.R
ENTRYPOINT []
