# Image for the R steps of MiamiOmics-RNAseq.
#   docker build -t ghcr.io/pks72/miamiomics-rnaseq:0.9.0 -f containers/Dockerfile containers/
#   docker push ghcr.io/pks72/miamiomics-rnaseq:0.9.0
# Singularity/Apptainer users pull it directly: apptainer pull docker://ghcr.io/pks72/miamiomics-rnaseq:0.9.0
FROM mambaorg/micromamba:1.5.10

LABEL org.opencontainers.image.source="https://github.com/pks72/MiamiOmics-RNAseq" \
      org.opencontainers.image.description="R/Bioconductor environment for MiamiOmics-RNAseq (DESeq2, apeglm, ashr, fgsea, clusterProfiler)" \
      org.opencontainers.image.licenses="MIT"

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -a -y

ENV PATH="/opt/conda/bin:${PATH}"
