# syntax=docker/dockerfile:1.7
FROM mambaorg/micromamba:2.0.5

ENV PATH=/opt/conda/bin:$PATH
RUN micromamba install --yes --name base --strict-channel-priority \
      --channel conda-forge --channel bioconda \
      python=3.11.15 numpy=1.26.4 \
      r-base=4.5.3 r-dplyr=1.1.4 r-ggplot2=4.0.3 r-readr=2.2.0 \
      r-scales=1.4.0 r-tidyr=1.3.1 \
    && micromamba clean --all --yes

COPY --chmod=0755 tools/mitochondrial_cpg_coverage/analyze_cohort.py /opt/mitochondrial-cpg-coverage/
COPY --chmod=0644 tools/pb_cpg_downsample/cpg_calls.py /opt/mitochondrial-cpg-coverage/
COPY --chmod=0644 tools/mitochondrial_cpg_coverage/scripts/plot_cohort.R /opt/mitochondrial-cpg-coverage/scripts/
CMD ["python3", "/opt/mitochondrial-cpg-coverage/analyze_cohort.py", "--help"]
