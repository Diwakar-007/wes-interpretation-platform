# ExomeLens hosted demo (Hugging Face Space, Docker SDK, free CPU tier: 2 vCPU / 16 GB RAM).
# The image holds the code and the conda environments; the ~8 GB annotation bundle is downloaded
# from a private Hugging Face dataset when the container starts (see start.sh).
FROM mambaorg/micromamba:1.5.10

USER root
RUN apt-get update && apt-get install -y --no-install-recommends git curl ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Code: cloned from GitHub so a Space "Factory rebuild" picks up the latest main branch
ARG REPO=https://github.com/Diwakar-007/wes-interpretation-platform
ARG REF=main
RUN git clone --depth 1 --branch "$REF" "$REPO" /app

# Same environments as the local install (envs/*.yml)
RUN micromamba create -y -n vep -f /app/envs/vep.yml \
    && micromamba create -y -n wesapp -f /app/envs/wesapp.yml \
    && micromamba run -n wesapp pip install --no-cache-dir -e /app/interpretation "huggingface_hub>=0.30" \
    && micromamba clean -afy

# Spaces run the container as UID 1000: data and job folders must be writable by it
RUN mkdir -p /srv/wes && chmod 777 /srv/wes

ENV WES_PUBLIC=1 \
    WES_DATA=/srv/wes \
    WES_FASTA=/srv/wes/refs/GRCh38.fa.gz \
    WES_CONDA=/opt/conda \
    WES_VEP_FORKS=2 \
    WES_ANNOTATION_NOTE="Hosted annotation uses a reduced VEP cache: population frequencies are available within 100 bp of Ensembl exons (all coding and splice variants), not for deep intronic or intergenic variants." \
    HOME=/tmp

EXPOSE 7860
CMD ["bash", "/app/deploy/space/start.sh"]
