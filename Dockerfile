# syntax=docker/dockerfile:1
#
# nf-battenberg — cgpBattenberg 1.4.0 for this pipeline, three targets from one file:
#
#   prod : the shipped image. cgpBattenberg 1.4.0 + impute2 + R + a Python
#          for bin/*.py, on a clean single-purpose base. Nothing else.
#            docker buildx build --target prod --platform=linux/amd64 \
#              -t shahcompbio/nf-battenberg:1.5.0 .
#
#   dev  : the full cgp toolchain (every CGP pipeline, the compilers). Shell in
#          to debug a battenberg build.
#            docker buildx build --target dev --platform=linux/amd64 -t nf-battenberg:dev .
#
#   test : prod + a smoke check as its final layer, so the build fails if the
#          toolchain is broken.
#            docker buildx build --target test --platform=linux/amd64 .
#
# Needs BuildKit (`docker buildx`, or DOCKER_BUILDKIT=1). amd64 only — the
# source image and the cgp binaries are amd64.
#
# CGP_IMAGE is the cgpBattenberg 1.4.0 toolchain, built by papaemmelab from the
# cancerit sources (PCAP-core 1.14.0, alleleCount 2.1.1, cgpVcf 1.3.1,
# cgpBattenberg 1.4.0 + finalise patch, impute2 2.3.2). docker/RECIPE.md is the
# from-source recipe, for when this build-time dependency is dropped.

ARG CGP_IMAGE=papaemmelab/docker-cgp:v1.1
ARG UBUNTU_VERSION=16.04
ARG PYTHON_VERSION=3.12

FROM ${CGP_IMAGE} AS cgp

# ---------------------------------------------------------------------------

FROM ubuntu:${UBUNTU_VERSION} AS prod
SHELL ["/bin/bash", "-euo", "pipefail", "-c"]

LABEL org.opencontainers.image.title="nf-battenberg" \
      org.opencontainers.image.description="cgpBattenberg 1.4.0 for the nf-battenberg pipeline" \
      org.opencontainers.image.source="https://github.com/shahcompbio/nf-battenberg" \
      org.opencontainers.image.version="1.5.0"

# xenial is still served from archive.ubuntu.com (ESM); only the apt cache
# hooks need touching so the BuildKit cache mount below actually persists.
RUN rm -f /etc/apt/apt.conf.d/docker-clean \
 && echo 'Binary::apt::APT::Keep-Downloaded-Packages "true";' > /etc/apt/apt.conf.d/keep-cache

# Runtime libraries only: no compilers, no -dev packages. r-base-core is
# xenial's R 3.2.3, the same R the copied $OPT/R-lib was built against.
ARG DEBIAN_FRONTEND=noninteractive
RUN --mount=type=cache,target=/var/cache/apt,sharing=locked \
    --mount=type=cache,target=/var/lib/apt,sharing=locked \
    apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates locales tzdata \
      r-base-core \
      libgd3 libgomp1 libcurl3-gnutls libxml2 libgfortran3 libblas3 liblapack3 \
      libicu55 libpng12-0 libjpeg-turbo8 libtiff5 \
      zlib1g liblzma5 libncurses5 bzip2 xz-utils psmisc time \
 && locale-gen en_US.UTF-8

# Python for bin/*.py (they need >= 3.7; xenial ships nothing usable). uv's
# standalone build targets glibc 2.17, so it runs on xenial's 2.23 — but the
# wheels must too: pandas/numpy/matplotlib past ~2.2/2.1/3.8 ship
# manylinux_2_28 only, so pin to the last releases with manylinux2014
# (glibc 2.17) wheels.
ARG PANDAS_VERSION=2.1.4
ARG NUMPY_VERSION=1.26.4
ARG MATPLOTLIB_VERSION=3.7.5
COPY --from=ghcr.io/astral-sh/uv:latest /uv /usr/local/bin/uv
ARG PYTHON_VERSION
RUN --mount=type=cache,target=/root/.cache/uv \
    uv venv --python "${PYTHON_VERSION}" /opt/py \
 && uv pip install --python /opt/py/bin/python --only-binary=:all: \
      "pandas==${PANDAS_VERSION}" "numpy==${NUMPY_VERSION}" \
      "matplotlib==${MATPLOTLIB_VERSION}"

# The cgpBattenberg 1.4.0 toolchain:
#  - /opt/bundle          perl libs, battenberg.pl, samtools, impute2, the .R scripts
#  - the perlbrew perl 5.18.4, kept at its build path so battenberg.pl's shebang
#    and perl's baked @INC resolve
#  - /usr/local/lib/R/site-library  the 76 R packages (copynumber, the Bioc bits, ...)
#  - /opt/bundle/.Rprofile  `library(methods)` — R 3.2 Rscript needs it explicitly
COPY --from=cgp /opt/bundle /opt/bundle
COPY --from=cgp /root/perl5/perlbrew/perls/perl-5.18.4 /root/perl5/perlbrew/perls/perl-5.18.4
COPY --from=cgp /usr/local/lib/R/site-library /usr/local/lib/R/site-library
RUN chmod a+rx /root

ENV OPT=/opt/bundle \
    LC_ALL=en_US.UTF-8 \
    LANG=en_US.UTF-8 \
    PERL5LIB=/opt/bundle/lib/perl5 \
    LD_LIBRARY_PATH=/opt/bundle/lib \
    R_PROFILE_USER=/opt/bundle/.Rprofile \
    PATH=/opt/py/bin:/root/perl5/perlbrew/perls/perl-5.18.4/bin:/opt/bundle/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin

USER 1000:1000
WORKDIR /work
CMD ["/bin/bash"]

# ---------------------------------------------------------------------------

FROM cgp AS dev
CMD ["/bin/bash"]

# ---------------------------------------------------------------------------

FROM prod AS test
SHELL ["/bin/bash", "-euo", "pipefail", "-c"]
RUN for c in battenberg.pl impute2 samtools Rscript python3; do command -v "$c"; done \
 && battenberg_version.pl \
 && perl -c "$(command -v battenberg.pl)" \
 && Rscript -e 'library(copynumber); library(readr); library(ggplot2)' \
 && python3 -c 'import pandas, matplotlib; print("pandas", pandas.__version__, "matplotlib", matplotlib.__version__)'
