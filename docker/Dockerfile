# ─── Base ────────────────────────────────────────────────────────────────────
FROM mambaorg/micromamba:1.5.8

LABEL maintainer="rnaseq-pipeline"
LABEL description="Bulk RNA-seq analysis: FastQC · MultiQC · Salmon · DESeq2"
LABEL version="1.0"

# ─── Conda environment ────────────────────────────────────────────────────────
# Copy environment spec as root so micromamba can write to /opt/conda
USER root

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml

RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba clean --all --yes \
    && rm /tmp/environment.yml

# Activate base env for all subsequent RUN / CMD layers
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# ─── Verify key tools are present ────────────────────────────────────────────
RUN fastqc --version \
    && multiqc --version \
    && salmon --version \
    && Rscript -e 'packageVersion("DESeq2")' \
    && Rscript -e 'packageVersion("tximport")'

# ─── Working directory ───────────────────────────────────────────────────────
WORKDIR /work

# Run as non-root by default (Nextflow passes -u $(id -u):$(id -g))
USER $MAMBA_USER
