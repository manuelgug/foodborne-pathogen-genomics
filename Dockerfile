# Analysis image (genome download + Python statistics/figures). Bioinformatics tools run in pinned BioContainers.
FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER envs/analysis.yml /tmp/analysis.yml
RUN micromamba install -y -n base -f /tmp/analysis.yml && micromamba clean --all --yes
ARG MAMBA_DOCKERFILE_ACTIVATE=1
ENV PATH=/opt/conda/bin:$PATH
