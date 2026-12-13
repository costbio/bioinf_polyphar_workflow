# polyphar CLI image. Build (from the repo root):
#   docker build --build-arg POLYPHAR_GIT_COMMIT=$(git rev-parse HEAD) \
#       -f docker/Dockerfile -t polyphar:dev .
# DoGSiteScorer and all credentials are deliberately NOT part of this image.
FROM mambaorg/micromamba:2.3.2-debian12-slim

USER root

RUN mkdir -p /polyphar_home /work \
 && chmod 1777 /polyphar_home /work

USER $MAMBA_USER

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml \
 && micromamba clean --all --yes \
 && rm /tmp/environment.yml

COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml pytest.ini README.md /src/
COPY --chown=$MAMBA_USER:$MAMBA_USER polyphar /src/polyphar
COPY --chown=$MAMBA_USER:$MAMBA_USER tests /src/tests
RUN /opt/conda/bin/pip install --no-cache-dir --no-deps /src

# Declared last on purpose: a changing build arg must not invalidate earlier layers.
ARG POLYPHAR_GIT_COMMIT=unknown

# Runs as an arbitrary host uid (--user), so nothing may need a writable home.
ENV PATH=/opt/conda/bin:$PATH \
    HOME=/tmp \
    MPLCONFIGDIR=/tmp/matplotlib \
    POLYPHAR_HOME=/polyphar_home \
    POLYPHAR_GIT_COMMIT=$POLYPHAR_GIT_COMMIT

WORKDIR /work
ENTRYPOINT ["polyphar"]
