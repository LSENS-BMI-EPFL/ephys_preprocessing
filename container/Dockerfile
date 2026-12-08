# =============================================================================
# ephys_preprocessing pipeline image (Docker; converted to Apptainer/Singularity for the clusters)
#
# Build from the repository root (see container/README.md):
#     docker build -f container/Dockerfile -t ephys-pipeline:0.2.0 .
# or let GitHub Actions build and publish it (.github/workflows/container.yml), then on the cluster:
#     apptainer pull ephys-pipeline_0.2.0.sif docker://ghcr.io/lsens-bmi-epfl/ephys-pipeline:0.2.0
#
# Reproducibility: Python packages are pinned in container/requirements.lock.txt (the versions of
# the image used for the 2026 runs), SpikeGLX tools and iblapps are pinned below, the Bombcell fix is
# applied at build time (container/patch_bombcell.py). Nothing is patched in a built image.
# CUDA: torch 2.3.1+cu121 runs on drivers >= 12.1 (Kuma: 12.6).
# =============================================================================

ARG CUDA_IMAGE=nvidia/cuda:12.1.1-cudnn8-runtime-ubuntu22.04

# ----------------------------------------------------------------------------
# Stage 1: Python environment
# ----------------------------------------------------------------------------
FROM ${CUDA_IMAGE} AS builder
ENV DEBIAN_FRONTEND=noninteractive PIP_NO_CACHE_DIR=1 PIP_DISABLE_PIP_VERSION_CHECK=1

RUN apt-get update && apt-get install -y --no-install-recommends \
        python3.11 python3.11-dev python3.11-venv python3-pip git build-essential \
    && rm -rf /var/lib/apt/lists/*

RUN python3.11 -m pip install --upgrade pip setuptools wheel \
 && python3.11 -m pip install torch==2.3.1 --index-url https://download.pytorch.org/whl/cu121

COPY container/requirements.lock.txt /tmp/requirements.lock.txt
RUN python3.11 -m pip install -r /tmp/requirements.lock.txt

COPY container/patch_bombcell.py /tmp/patch_bombcell.py
RUN python3.11 /tmp/patch_bombcell.py

# iblapps (atlaselectrophysiology, for the IBL alignment-GUI export) is not on PyPI: pinned clone
ARG IBLAPPS_COMMIT=75adc1015e49fbf7fd1e7f0bc328babf8cf9164f
RUN git clone --filter=blob:none https://github.com/int-brain-lab/iblapps.git /opt/iblapps \
 && git -C /opt/iblapps checkout ${IBLAPPS_COMMIT} \
 && rm -rf /opt/iblapps/.git

# ----------------------------------------------------------------------------
# Stage 2: runtime
# ----------------------------------------------------------------------------
FROM ${CUDA_IMAGE}
ENV DEBIAN_FRONTEND=noninteractive

# 32-bit libraries for the SpikeGLX command-line tools; Qt libs for PyQt imports in iblapps
RUN dpkg --add-architecture i386 && apt-get update && apt-get install -y --no-install-recommends \
        python3.11 libgomp1 libc6:i386 libstdc++6:i386 wget unzip ca-certificates \
        libqt5core5a libqt5gui5 libqt5widgets5 libxcb-xinerama0 \
    && rm -rf /var/lib/apt/lists/* \
    && update-alternatives --install /usr/bin/python3 python3 /usr/bin/python3.11 1 \
    && update-alternatives --install /usr/bin/python python /usr/bin/python3.11 1

COPY --from=builder /usr/local/lib/python3.11 /usr/local/lib/python3.11
COPY --from=builder /usr/local/bin /usr/local/bin
COPY --from=builder /opt/iblapps /opt/iblapps

# SpikeGLX tools (CatGT, TPrime, C_Waves, OverStrike). The download URLs serve the latest release;
# the versions in the image are listed by `ls /opt/tools` and recorded in the build log.
RUN mkdir -p /opt/tools && cd /opt/tools \
 && for t in CatGT TPrime C_Waves OverStrike; do \
        wget -q https://billkarsh.github.io/SpikeGLX/Support/${t}LnxApp.zip \
        && unzip -q ${t}LnxApp.zip && rm ${t}LnxApp.zip \
        && (cd ${t}-linux && chmod +x install.sh && ./install.sh) || exit 1; \
    done \
 && ls -la /opt/tools

WORKDIR /opt/ephys
COPY pyproject.toml README.md CHANGELOG.md ./
COPY ephys_preprocessing ./ephys_preprocessing
COPY config ./config
COPY scripts ./scripts

# Package on PYTHONPATH (not installed into site-packages), so binding a checkout over
# /opt/ephys/ephys_preprocessing runs that code without rebuilding the image.
ENV PYTHONPATH=/opt/ephys \
    IBLAPPS_PATH=/opt/iblapps \
    PATH=/opt/tools/CatGT-linux:/opt/tools/TPrime-linux:/opt/tools/OverStrike-linux:/opt/tools/C_Waves-linux:$PATH \
    NVIDIA_VISIBLE_DEVICES=all \
    NVIDIA_DRIVER_CAPABILITIES=compute,utility
RUN printf '#!/bin/sh\nexec python3.11 -m ephys_preprocessing.pipeline "$@"\n' > /usr/local/bin/ephys-preprocess \
 && printf '#!/bin/sh\nexec python3.11 -m ephys_preprocessing.checks "$@"\n' > /usr/local/bin/ephys-check \
 && chmod +x /usr/local/bin/ephys-preprocess /usr/local/bin/ephys-check \
 && python3.11 -c "import ephys_preprocessing.pipeline, spikeinterface, kilosort, torch; print('import ok')"

ARG VERSION=0.2.0
LABEL org.opencontainers.image.title="ephys-pipeline" \
      org.opencontainers.image.description="Neuropixels preprocessing: CatGT, DREDge, Kilosort 4, Bombcell, TPrime, C_Waves, IBL export" \
      org.opencontainers.image.source="https://github.com/LSENS-BMI-EPFL/ephys_preprocessing" \
      org.opencontainers.image.version="${VERSION}"

ENTRYPOINT ["python3.11", "-m", "ephys_preprocessing.pipeline"]
CMD ["--help"]
