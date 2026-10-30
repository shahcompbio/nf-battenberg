# syntax=docker/dockerfile:1
#
# nf-battenberg — upstream R Battenberg 3.0.0 for this pipeline, three targets from one file:
#
#   prod : the shipped image. R, Battenberg 3.0.0 (ASCAT 3.2.0, igordot copynumber), impute2,
#          alleleCounter, samtools for READ_BAM_META, and Python with pandas and matplotlib
#          for bin/*.py.
#            docker buildx build --target prod --platform=linux/amd64 --load \
#              -t shahcompbio/nf-battenberg:3.0.0 .
#
#   dev  : adds the R toolchain, devtools and lintr, and the Battenberg source in /src.
#          Shell into it to work on the R package.
#            docker buildx build --target dev --platform=linux/amd64 --load -t nf-battenberg:3.0.0-dev .
#
#   test : prod plus a smoke check as its final layer, so the build fails if a tool is missing.
#            docker buildx build --target test --platform=linux/amd64 --load -t nf-battenberg:3.0.0-test .
#
# Every source is fetched at a pinned commit or checksum, so the build uses no context
# (.dockerignore keeps it empty). linux/amd64 only: impute2 ships as an x86_64 static binary.
# Needs BuildKit (DOCKER_BUILDKIT=1, or use `docker buildx`).

ARG UBUNTU_VERSION=24.04

# r2u serves CRAN and Bioconductor packages as apt binaries, so only the GitHub packages compile.
FROM rocker/r2u:${UBUNTU_VERSION} AS builder
SHELL ["/bin/bash", "-euo", "pipefail", "-c"]
RUN rm -f /etc/apt/apt.conf.d/docker-clean \
 && echo 'Binary::apt::APT::Keep-Downloaded-Packages "true";' > /etc/apt/apt.conf.d/keep-cache
RUN --mount=type=cache,target=/var/cache/apt,sharing=locked \
    --mount=type=cache,target=/var/lib/apt,sharing=locked \
    apt-get update && apt-get install -y --no-install-recommends libhts-dev

ADD --keep-git-dir=false https://github.com/cancerit/alleleCount.git#64c5f3f5b4d14a5c87bbeea860bf8bc6c5930c79 /tmp/alleleCount
RUN cd /tmp/alleleCount/c \
 && gcc -O3 -DALLELECOUNTER_VERSION='"4.3.0"' -Isrc -I/usr/include/htslib \
      -o /usr/local/bin/alleleCounter src/bam_access.c src/alleleCounter.c -lhts \
 && rm -rf /tmp/alleleCount

ADD --checksum=sha256:95615900464505ddff4251137523740c7f35ac2865eb1eac4d8584ab15a8c45f \
    https://mathgen.stats.ox.ac.uk/impute/impute_v2.3.2_x86_64_static.tgz /tmp/impute2.tgz
RUN tar -xzf /tmp/impute2.tgz -C /tmp \
 && mv /tmp/impute_v2.3.2_x86_64_static/impute2 /usr/local/bin/impute2 \
 && rm -rf /tmp/impute2.tgz /tmp/impute_v2.3.2_x86_64_static

# remotes resolves dependencies from CRAN only, so the Bioconductor ones are named here.
RUN --mount=type=cache,target=/var/cache/apt,sharing=locked \
    --mount=type=cache,target=/var/lib/apt,sharing=locked \
    install.r BiocGenerics GenomicRanges IRanges S4Vectors VariantAnnotation

# README requires the igordot fork of copynumber; ASCAT is pinned to v3.2.0.
# warn = 2 because remotes reports a failed install as a warning, not an error.
ADD --keep-git-dir=false https://github.com/igordot/copynumber.git#c00fce95dcce7b1d56b902459945e4bc3f55b1b4 /tmp/copynumber
ADD --keep-git-dir=false https://github.com/VanLoo-lab/ascat.git#4445969adf5956d0aa1f4b6e393cf31d8a34fb95 /tmp/ascat
RUN --mount=type=cache,target=/var/cache/apt,sharing=locked \
    --mount=type=cache,target=/var/lib/apt,sharing=locked \
    Rscript -e 'options(warn = 2); remotes::install_local(c("/tmp/copynumber", "/tmp/ascat/ASCAT"), upgrade = "never")' \
 && rm -rf /tmp/copynumber /tmp/ascat

# Battenberg 3.0.0 (tag v3.0.0).
ADD --keep-git-dir=false https://github.com/Wedge-lab/battenberg.git#57a8f7eef28587d93bf8a4bf8cc3e2af55e996ac /src
RUN --mount=type=cache,target=/var/cache/apt,sharing=locked \
    --mount=type=cache,target=/var/lib/apt,sharing=locked \
    Rscript -e 'options(warn = 2); remotes::install_deps("/src", upgrade = "never")' \
 && R CMD INSTALL /src

# prod reinstalls the CRAN and Bioconductor dependencies as apt packages; record which ones.
# The GitHub packages live in /usr/local/lib/R/site-library and are copied over instead.
RUN Rscript -e 'deps <- unique(unlist(tools::package_dependencies(c("Battenberg", "ASCAT", "copynumber"), db = installed.packages(), which = c("Depends", "Imports")))); dirs <- file.path("/usr/lib/R/site-library", deps); writeLines(dirs[dir.exists(dirs)], "/tmp/r-dirs.txt")' \
 && xargs dpkg -S < /tmp/r-dirs.txt | cut -d: -f1 | sort -u > /opt/r-debs.txt \
 && rm /tmp/r-dirs.txt

# ---------------------------------------------------------------------------

FROM builder AS dev
RUN --mount=type=cache,target=/var/cache/apt,sharing=locked \
    --mount=type=cache,target=/var/lib/apt,sharing=locked \
    install.r devtools lintr
WORKDIR /src
CMD ["/bin/bash"]

# ---------------------------------------------------------------------------

FROM ubuntu:${UBUNTU_VERSION} AS prod
SHELL ["/bin/bash", "-euo", "pipefail", "-c"]

LABEL org.opencontainers.image.title="nf-battenberg" \
      org.opencontainers.image.description="Battenberg 3.0.0 for the nf-battenberg pipeline" \
      org.opencontainers.image.source="https://github.com/shahcompbio/nf-battenberg" \
      org.opencontainers.image.version="3.0.0"

ENV LANG=C.UTF-8
RUN rm -f /etc/apt/apt.conf.d/docker-clean \
 && echo 'Binary::apt::APT::Keep-Downloaded-Packages "true";' > /etc/apt/apt.conf.d/keep-cache
# ca-certificates comes first: the CRAN and r2u repositories are https-only.
RUN --mount=type=cache,target=/var/cache/apt,sharing=locked \
    --mount=type=cache,target=/var/lib/apt,sharing=locked \
    apt-get update && apt-get install -y --no-install-recommends ca-certificates
COPY --from=builder /etc/apt/sources.list.d/cran.sources /etc/apt/sources.list.d/r2u.sources /etc/apt/sources.list.d/
COPY --from=builder /etc/apt/trusted.gpg.d/cran_ubuntu_key.asc /etc/apt/trusted.gpg.d/dirk_eddelbuettel_pubkey.asc /etc/apt/trusted.gpg.d/
COPY --from=builder /etc/apt/preferences.d/99r2u /etc/apt/preferences.d/99r2u
COPY --from=builder /opt/r-debs.txt /opt/r-debs.txt
RUN --mount=type=cache,target=/var/cache/apt,sharing=locked \
    --mount=type=cache,target=/var/lib/apt,sharing=locked \
    apt-get update \
 && xargs apt-get install -y --no-install-recommends \
      libhts3t64 samtools python3 python3-pandas python3-matplotlib < /opt/r-debs.txt

COPY --from=builder /usr/local/lib/R/site-library /usr/local/lib/R/site-library
COPY --from=builder /usr/local/bin/alleleCounter /usr/local/bin/impute2 /usr/local/bin/

USER 1000:1000
WORKDIR /work
CMD ["/bin/bash"]

# ---------------------------------------------------------------------------

FROM prod AS test
RUN command -v impute2 samtools python3 Rscript alleleCounter \
 && Rscript -e 'library(Battenberg); library(copynumber); library(ASCAT)' \
 && python3 -c 'import pandas, matplotlib; print("pandas", pandas.__version__, "matplotlib", matplotlib.__version__)'
