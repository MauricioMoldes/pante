# PanTE container: dfam/tetools + everything else the pipeline calls.
#
# From dfam/tetools (Debian 12):
#   RepeatMasker 4.2.6, RepeatModeler 2.0.9 (+ LTRStruct deps), rmblast, TRF,
#   RECON, RepeatScout, HMMER, GenomeTools 1.6.4, Dfam 4.0 curated (FamDB 3.0)
# Added here:
#   micromamba env (/opt/pante-env): Infernal, tRNAscan-SE, MMseqs2, vsearch,
#     bedtools, Python 3.12 + Biopython/intervaltree/gffpal, R + DECIPHER
#   MITE-Finder II and EAHelitron (latest upstream commits, Sep 2024 / Feb 2024)
#   gffpal stays at 4544248: newer gffpal changed its API and breaks PanTE's
#   bin/*2gff.py scripts
#
# Only selected env binaries are put on PATH (via /opt/pante/bin), so the
# env's perl never shadows the system perl that RepeatMasker relies on.
#
# Build:  containers/build.sh   (Docker image + Singularity .sif)

ARG TETOOLS_TAG=2.01
FROM dfam/tetools:${TETOOLS_TAG}

ARG TETOOLS_TAG
ARG MITEFINDER_COMMIT=868e05e
ARG EAHELITRON_COMMIT=b3eb7ae
ARG GFFPAL_COMMIT=4544248
ARG MICROMAMBA_URL=https://micro.mamba.pm/api/micromamba/linux-64/latest

LABEL org.opencontainers.image.title="pante" \
      org.opencontainers.image.source="https://github.com/MauricioMoldes/pante" \
      pante.tetools="${TETOOLS_TAG}" \
      pante.mitefinder="${MITEFINDER_COMMIT}" \
      pante.eahelitron="${EAHELITRON_COMMIT}" \
      pante.gffpal="${GFFPAL_COMMIT}"

USER root
ENV DEBIAN_FRONTEND=noninteractive

# System packages: gawk (scripts use gensub), build tools for MITE-Finder,
# Parallel::ForkManager for EAHelitron
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
      bzip2 \
      ca-certificates \
      curl \
      g++ \
      gawk \
      git \
      libparallel-forkmanager-perl \
      make \
 && rm -rf /var/lib/apt/lists/*

# Conda tools
COPY environment.yml /opt/pante/environment.yml
RUN curl -fsSL "${MICROMAMBA_URL}" | tar -xj -C /usr/local bin/micromamba \
 && micromamba create -y -p /opt/pante-env -f /opt/pante/environment.yml \
 && /opt/pante-env/bin/pip install --no-cache-dir \
      "git+https://github.com/darcyabjones/gffpal.git@${GFFPAL_COMMIT}" \
 && micromamba env export -p /opt/pante-env --explicit > /opt/pante/environment.lock.txt \
 && micromamba clean -a -y

# Expose selected env tools. tRNAscan-SE is run with the env's perl explicitly.
RUN mkdir -p /opt/pante/bin \
 && for t in python python3 pip \
             cmscan cmsearch cmpress cmstat \
             mmseqs vsearch bedtools \
             R Rscript gffpal; do \
      ln -s "/opt/pante-env/bin/${t}" "/opt/pante/bin/${t}"; \
    done \
 && printf '#!/bin/sh\nexec /opt/pante-env/bin/perl /opt/pante-env/bin/tRNAscan-SE "$@"\n' \
      > /opt/pante/bin/tRNAscan-SE \
 && chmod 755 /opt/pante/bin/tRNAscan-SE

# MITE-Finder II (its Makefile moves the binary into bin/; drop the bundled prebuilt ones)
RUN git clone https://github.com/screamer/miteFinder.git /tmp/mitefinder \
 && cd /tmp/mitefinder \
 && git checkout "${MITEFINDER_COMMIT}" \
 && rm -f bin/miteFinder* \
 && make \
 && mkdir -p /opt/mitefinder/bin \
 && mv bin/miteFinder /opt/mitefinder/bin/ \
 && mv profile /opt/mitefinder/ \
 && rm -rf /tmp/mitefinder

# EAHelitron (line 1 starts with a UTF-8 BOM, so replace the whole shebang line)
RUN git clone https://github.com/dontkme/EAHelitron.git /opt/eahelitron \
 && cd /opt/eahelitron \
 && git checkout "${EAHELITRON_COMMIT}" \
 && rm -rf .git \
 && sed -i '1d' EAHelitron \
 && sed -i '1i #!/usr/bin/perl' EAHelitron \
 && chmod 755 EAHelitron

ENV PATH=/opt/pante/bin:/opt/mitefinder/bin:/opt/eahelitron:/opt/genometools/bin:${PATH} \
    MITEFINDER_PROFILE=/opt/mitefinder/profile/pattern_scoring.txt \
    PYTHONNOUSERSITE=1

# Fail the build early if anything is missing
COPY smoke_test.sh /opt/pante/smoke_test.sh
RUN sh /opt/pante/smoke_test.sh
