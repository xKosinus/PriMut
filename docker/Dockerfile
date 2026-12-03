#  production Dockerfile
# Site-directed mutagenesis experiment planning with a modern GUI
# to build the docker image, call :
# docker build -f docker/Dockerfile -t primut:0.0.0 .
# docker run --name primut primut:0.0.0
# see also https://snyk.io/blog/best-practices-containerizing-python-docker/
# s. https://github.com/astral-sh/uv-docker-example/blob/main/multistage.Dockerfile
# s. https://github.com/ArjanCodes/examples/tree/main/2025/efficient-python-dockerfile

# to get the digest (=sha fingerprint) run:
# docker images --digests | grep python

ARG PYTHON_VERSION=3.13
ARG BASE_LAYER=bookworm

# add correct path to build image here ...
FROM python:${PYTHON_VERSION}-slim AS build_image
COPY --from=ghcr.io/astral-sh/uv:latest /uv /uvx /bin/ 
# to minimize image size one could build like (https://mherman.org/presentations/dockercon-2018/#39):
# using wheels


ENV LANG=C.UTF-8\
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1\
    UV_COMPILE_BYTECODE=1 \
    DEBIAN_FRONTEND=noninteractive \
    UV_LINK_MODE=copy \
    UV_PYTHON_DOWNLOADS=never \
    UV_PYTHON=${PYTHON_VERSION} \
    PROJECT_ROOT=/opt/
ENV UV_PROJECT_ENVIRONMENT=${PROJECT_ROOT}/.venv 

# Debian package caching
ARG APT_PROXY
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        git \
        build-essential \
        gcc \
        curl \
    && rm -rf /var/lib/apt/lists/*

WORKDIR ${PROJECT_ROOT}

# Install the project's dependencies using the lockfile and settings
RUN --mount=type=cache,target=/root/.cache/uv \
    --mount=type=bind,source=uv.lock,target=uv.lock \
    --mount=type=bind,source=pyproject.toml,target=pyproject.toml \
    uv sync --frozen --no-install-project --no-dev

# Install the project
RUN --mount=type=cache,target=/root/.cache/uv \
    --mount=type=bind,source=uv.lock,target=uv.lock \
    --mount=type=bind,source=pyproject.toml,target=pyproject.toml \
    uv sync --frozen --no-dev

# Alpine generated some very strange errors, since it was not handling cython based binary packages correctly
FROM python:${PYTHON_VERSION}-slim AS final_image
ARG PYTHON_VERSION=3.13

LABEL maintainer="mark doerr <mark.doerr@uni-greifswald.de>"
LABEL version="0.0.0"
LABEL description="PriMut — site-directed mutagenesis experiment planning with a modern GUI (production)"

ENV LANG=C.UTF-8\
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1\
    UV_COMPILE_BYTECODE=1 \
    DEBIAN_FRONTEND=noninteractive \
    PROJECT_ROOT=/opt/
ENV UV_PROJECT_ENVIRONMENT=${PROJECT_ROOT}/.venv 


# Qt (PySide6) runtime libraries needed to import QtWidgets, even headless:
# libGL.so.1 (libgl1), libEGL, libxkbcommon-x11, libdbus, fontconfig and libxcb-cursor0
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        libgl1 \
        libglx-mesa0 \
        libegl1 \
        libxkbcommon-x11-0 \
        libdbus-1-3 \
        libfontconfig1 \
        libxcb-cursor0 \
    && rm -rf /var/lib/apt/lists/*

# Create non-root user 'appuser' for security BEFORE setting workdir
# some base image allow the --disabled-login flag
# remove set -x for production images (it is only for debugging)
RUN set -x \
    && adduser appuser \
    && groupadd -r appuser && useradd -r -g appuser appuser -m -d /home/appuser
    #--disabled-password  --no-create-home --gecos "" 

WORKDIR ${PROJECT_ROOT}

# Set working directory and change ownership
# Copy the environment, but not the source code
COPY --from=build_image --chown=appuser:appuser ${PROJECT_ROOT} .
# copy the entrypoint script
COPY --chown=appuser:appuser entrypoint.production.sh entrypoint.production.sh
RUN chmod +x entrypoint.production.sh

RUN chown -R appuser:appuser ${PROJECT_ROOT}

# set the PATH to include the virtual environment
ENV PATH="$UV_PROJECT_ENVIRONMENT/bin:$PATH"

USER appuser

# Expose the port the app runs on

# PriMut is a desktop GUI application. To run it headless (e.g. to exercise the
# CLI inside the container) use `primut --cli ...`. The container entrypoint
# defaults to `primut` (the GUI) but can be overridden.
CMD [ "primut" ]
