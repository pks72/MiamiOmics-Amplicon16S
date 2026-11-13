# Image for the R steps of MiamiOmics-Amplicon16S.
# Build:  docker build -t ghcr.io/pks72/miamiomics-amplicon16s:0.9.0 -f containers/Dockerfile containers/
# Push:   docker push ghcr.io/pks72/miamiomics-amplicon16s:0.9.0
FROM mambaorg/micromamba:1.5.10
LABEL org.opencontainers.image.source="https://github.com/pks72/MiamiOmics-Amplicon16S" \
      org.opencontainers.image.description="R/Bioconductor environment (DADA2, phyloseq, vegan, ALDEx2, DECIPHER, phangorn) for MiamiOmics-Amplicon16S" \
      org.opencontainers.image.licenses="MIT"
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes
ARG MAMBA_DOCKERFILE_ACTIVATE=1
ENV PATH=/opt/conda/bin:$PATH
