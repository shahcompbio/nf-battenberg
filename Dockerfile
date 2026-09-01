# syntax=docker/dockerfile:1
#
# nf-battenberg — a self-contained alternative to the bare upstream
# papaemmelab/docker-cgp:v1.1 image. It is that image plus this repo's
# bundled assets/ (the Nim allele-count binaries and the R plotting scripts)
# baked in at /opt/nf-battenberg/assets, with the binaries on PATH.
#
#   prod : the only target. Ship it as shahcompbio/nf-battenberg:<version>.
#            docker buildx build --platform=linux/amd64 \
#              -t shahcompbio/nf-battenberg:1.5.0 .
#
# Single stage on purpose: nothing is compiled or pip/apt-installed here (the
# Nim binaries are prebuilt and committed), so the builder/dev/test split and
# the BuildKit cache mounts from the dockerfile-style skill have nothing to
# cache. Rebuild the binaries for another arch with assets/*.nim — see README.md.

ARG CGP_VERSION=v1.1
FROM papaemmelab/docker-cgp:${CGP_VERSION}

COPY assets/ /opt/nf-battenberg/assets/
RUN chmod +x /opt/nf-battenberg/assets/allele_count \
             /opt/nf-battenberg/assets/label_position_by_index
ENV PATH=/opt/nf-battenberg/assets:$PATH
