# The pinned pip profile supplies CUDA libraries and cuDNN.
# NOTE: Built images download AlphaFold2 parameters (CC-BY-4.0) and NVIDIA proprietary
# CUDA / cuEquivariance wheels. Redistribute an image containing PyRosetta only if your
# applicable PyRosetta agreement expressly permits that distribution.
# See /app/LICENSE, /app/AGENTS.md, /app/CLAUDE.md, /app/LICENSES/, and /app/THIRD_PARTY_LICENSES.md.
FROM nvidia/cuda:12.9.1-base-ubuntu22.04 AS repo-src
ARG WITH_PYROSETTA=false
COPY . /src
RUN if [ "${WITH_PYROSETTA}" != "true" ]; then rm -f /src/functions/DAlphaBall.gcc; fi

# Pre-build the optional vendored CUDA Amber99SB relax binary (omm-relax) for sm_80-120 + PTX
# without adding CUDA devel toolchains into the final runtime image.
FROM nvidia/cuda:12.9.1-devel-ubuntu22.04 AS omm-builder
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && \
    apt-get install -y --no-install-recommends g++ && \
    rm -rf /var/lib/apt/lists/*
WORKDIR /omm_build
COPY third_party/omm_relax /omm_build
RUN bash /omm_build/build_omm_relax.sh --archs=portable --force

FROM nvidia/cuda:12.9.1-base-ubuntu22.04

LABEL org.opencontainers.image.vendor="Ariax Bio, LLC"
LABEL org.opencontainers.image.source="https://github.com/cytokineking/FreeBindCraft"
LABEL org.opencontainers.image.description="FreeBindCraft GPU runtime"
LABEL bio.ariax.freebindcraft.license="LicenseRef-AriaxBio-SAL-1.2" \
      bio.ariax.freebindcraft.license-file="/app/LICENSE" \
      bio.ariax.freebindcraft.agents-policy-file="/app/AGENTS.md" \
      bio.ariax.freebindcraft.claude-policy-file="/app/CLAUDE.md" \
      bio.ariax.freebindcraft.licenses-dir="/app/LICENSES" \
      bio.ariax.freebindcraft.third-party-notices="/app/LICENSES/THIRD_PARTY_NOTICES.md" \
      bio.ariax.freebindcraft.third-party-licenses="/app/THIRD_PARTY_LICENSES.md"

ENV DEBIAN_FRONTEND=noninteractive \
    TZ=Etc/UTC

# OS dependencies
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
      bash \
      ca-certificates \
      curl \
      git \
      rsync \
      libgfortran5 \
      tmux \
      wget \
      build-essential \
      pkg-config \
      procps \
      unzip && \
    rm -rf /var/lib/apt/lists/*

# Install Miniforge (Conda) at /miniforge3
ENV CONDA_DIR=/miniforge3
RUN curl -fLsS --retry 5 --retry-delay 3 --connect-timeout 30 --speed-time 30 --speed-limit 10240 \
      https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh -o /tmp/miniforge.sh && \
    bash /tmp/miniforge.sh -b -p ${CONDA_DIR} && \
    rm -f /tmp/miniforge.sh

# Put conda on PATH
ENV PATH=${CONDA_DIR}/bin:${PATH}

# Improve conda robustness and cleanup
RUN conda config --set channel_priority strict && \
    conda config --set always_yes yes && \
    conda update -n base -c conda-forge conda && \
    conda clean -afy

# Create workdir and copy project (without DAlphaBall.gcc in default PyRosetta-free layers)
WORKDIR /app
COPY --from=repo-src /src /app
COPY --from=omm-builder /omm_build/bin/ /app/third_party/omm_relax/bin/

# Ensure helper binaries are executable (also handled by installer)
RUN chmod +x /app/functions/dssp || true && \
    chmod +x /app/functions/sc || true && \
    chmod +x /app/functions/FASPR || true

# Build environment and download AF2 weights without PyRosetta
# The installer supplies the pinned pip CUDA 12 profile; builds need no GPU.
# Allow toggling PyRosetta install at build-time
ARG WITH_PYROSETTA=false
ARG WITH_TMOL=true
ARG WITH_ARIAX_FORMERS=true
ARG ARIAX_FORMERS_SPEC="ariax-formers>=0.1.0"
ENV WITH_PYROSETTA=${WITH_PYROSETTA} \
    WITH_TMOL=${WITH_TMOL} \
    WITH_ARIAX_FORMERS=${WITH_ARIAX_FORMERS} \
    FREEBINDCRAFT_ARIAX_FORMERS_SPEC=${ARIAX_FORMERS_SPEC}
RUN bash -lc 'source "${CONDA_DIR}/etc/profile.d/conda.sh" && \
    EXTRA_ARGS=(); \
    if [ "${WITH_PYROSETTA}" != "true" ]; then EXTRA_ARGS+=(--no-pyrosetta); fi; \
    if [ "${WITH_TMOL}" != "true" ]; then EXTRA_ARGS+=(--no-tmol); fi; \
    if [ "${WITH_ARIAX_FORMERS}" != "true" ]; then EXTRA_ARGS+=(--no-ariax-formers); \
    elif [ -n "${FREEBINDCRAFT_ARIAX_FORMERS_SPEC}" ]; then EXTRA_ARGS+=(--ariax-formers "${FREEBINDCRAFT_ARIAX_FORMERS_SPEC}"); fi; \
    bash /app/install_bindcraft.sh --pkg_manager conda --cuda-profile --skip-gpu-check "${EXTRA_ARGS[@]}" && \
    conda clean -afy && rm -rf /root/.cache/pip'

# Default environment
ENV PATH=${CONDA_DIR}/envs/BindCraft/bin:${CONDA_DIR}/bin:${PATH} \
    LD_LIBRARY_PATH="" \
    JAX_PLATFORMS=cuda \
    PYTHONUNBUFFERED=1 \
    BINDCRAFT_HOME=/app \
    TMOL_PYTHON=${CONDA_DIR}/envs/BindCraft/tmol-venv/bin/python

# Use the CUDA plugin shipped with the tested OpenMM profile.
ENV OPENMM_PLATFORM_ORDER=CUDA \
    OPENMM_DEFAULT_PLATFORM=CUDA

# Pass-through entrypoint that execs args
COPY docker-entrypoint.sh /usr/local/bin/bindcraft-entrypoint.sh
RUN chmod +x /usr/local/bin/bindcraft-entrypoint.sh
ENTRYPOINT ["/usr/local/bin/bindcraft-entrypoint.sh"]

# Default command prints help
CMD ["python", "bindcraft.py", "--help"]
