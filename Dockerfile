# Cartograph: one image for the hosted site and the downloadable version.
#
#   docker build -t cartograph .
#   docker run --rm -p 7860:7860 cartograph                        # web profile
#   docker run --rm -p 7860:7860 -e CARTOGRAPH_PROFILE=full \
#              -e CARTOGRAPH_WORKERS=4 cartograph                  # full profile
#
# Then open http://localhost:7860. See DEPLOY.md.
#
# The base is multi-arch (amd64 and arm64), so the same Dockerfile builds on
# x86 machines and on the Oracle ARM server. The conda-forge RDKit build
# differs between the two, which is why the PMI reproducibility gate has to
# be run inside the image on each architecture (DEPLOY.md).

ARG BASE_IMAGE=mambaorg/micromamba:2.9.0-debian12-slim
FROM ${BASE_IMAGE}

# ── 1. Conda environment ─────────────────────────────────────────────
# Copied and solved before the code, so a code change does not re-solve it.
# environment.yml pins RDKit exactly; everything else is pinned to minor
# version and solved for this platform.
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install --yes --name base --file /tmp/environment.yml \
 && micromamba clean --all --yes \
 && rm -rf /home/$MAMBA_USER/.cache/pip

# Makes every RUN below execute inside the activated base environment.
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# umap-learn's numba functions are compiled with cache=True and refuse to
# import if numba has nowhere writable to put that cache. Give it /tmp
# rather than relying on the environment's own folder being writable.
ENV NUMBA_CACHE_DIR=/tmp/numba-cache

# ── 2. Application ───────────────────────────────────────────────────
# What is copied is decided by .dockerignore, which lists what is allowed in
# rather than what is kept out. Files are owned by root and read-only to the
# app user; only fragment_cache/ is writable.
WORKDIR /app
COPY . .

USER root
RUN mkdir -p fragment_cache && chown $MAMBA_USER:$MAMBA_USER fragment_cache
USER $MAMBA_USER

# ── 3. Warm the fragment cache ───────────────────────────────────────
# Importing the server validates every fragment library and writes
# fragment_cache/ for the RDKit in this image (README, "Fragment cache").
# Doing it here costs several minutes once per build instead of on every
# container start. The build fails if the cache comes out empty.
RUN python -c "import server" \
 && test "$(find fragment_cache -name '*.json' | wc -l)" -gt 0

# ── 4. Runtime ───────────────────────────────────────────────────────
# The web profile is the default; override with -e for the full profile.
# Paths such as Background_Datasets/ are resolved from the working
# directory, which is /app.
ENV CARTOGRAPH_PROFILE=web \
    CARTOGRAPH_WORKERS=2 \
    PORT=7860 \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1

EXPOSE 7860

HEALTHCHECK --interval=30s --timeout=5s --start-period=60s --retries=3 \
  CMD /opt/conda/bin/python -c "import os, urllib.request as u; u.urlopen('http://127.0.0.1:%s/app_config' % os.environ.get('PORT', '7860'), timeout=4)" || exit 1

# The base image's entrypoint activates the environment and then execs this.
CMD ["sh", "-c", "exec uvicorn server:app --host 0.0.0.0 --port \"$PORT\""]
