# cgpBattenberg 1.4.0 — from-source recipe

The `Dockerfile` in the repo root builds the runtime image by copying the
cgpBattenberg 1.4.0 toolchain out of `papaemmelab/docker-cgp:v1.1` (a public
Docker Hub image) and dropping it onto a clean, single-purpose base. This file
records how that toolchain is built from the cancerit sources, so the
build-time dependency on `papaemmelab/docker-cgp` can be removed later without
re-doing the archaeology.

## Why it isn't the default

cgpBattenberg 1.4.0 (2016) has no upstream Dockerfile — the first one appears
at tag `3.5.0`, and 3.x is a different pipeline (`-gender` replaces `-is-male`,
a `gccorrect` stage is added, output names change). Building 1.4.0 means
reproducing a 2016 Sanger stack:

- Ubuntu 16.04 (xenial, EOL; `apt` must be repointed to `old-releases.ubuntu.com`)
- `perlbrew` perl **5.18.4** (`--thread`), gcc/g++ **4.9**
- samtools **0.1.20** and htslib **1.2 / 1.2.1** built from source inside
  PCAP-core and alleleCount (each needs `-fPIC` / `-fcommon` nudges on a modern
  toolchain)
- several `curl http://xrl.us/cpanm` calls in the `setup.sh` scripts — that
  host is dead; pre-stage a working `cpanm` (`cpanminus` apt package, or
  `https://cpanmin.us/`) and neutralise those lines

The default build (`FROM papaemmelab/docker-cgp:v1.1` as `CGP_IMAGE`) is built
and smoke-tested (`docker buildx build --target test`); this from-source path
is not.

## Components and pinned versions

| Component | Version | Source |
|---|---|---|
| PCAP-core | `v1.14.0` | `github.com/cancerit/PCAP-core` — `./setup.sh $OPT`; builds samtools 0.1.20, htslib 1.2.1, `bam_stats`, the `PCAP::*` perl libs |
| alleleCount | `v2.1.1` | `github.com/cancerit/alleleCount` — **perl module only** (`cd perl && perl Makefile.PL INSTALL_BASE=$OPT && make install`); cgpBattenberg's `setup.sh` checks `require Sanger::CGP::AlleleCount`. The `alleleCounter` C binary is **not** needed — `assets/allele_count` (Nim) replaces it |
| cgpVcf | `v1.3.1` | `github.com/cancerit/cgpVcf` — `./setup.sh $OPT`; builds tabix 0.2.6 |
| cgpBattenberg | `1.4.0` | `github.com/cancerit/cgpBattenberg` — `cpanm Archive::Extract@0.80 DB_File@1.827` first, then `./setup.sh $OPT`. Installs into `$OPT=/opt/bundle`; the share `.R` scripts land at `$OPT/lib/perl5/auto/share/module/Sanger-CGP-Battenberg-Implement/battenberg/` (the `path_battenberg` default in `nextflow.config`) |
| impute2 | `v2.3.2` | `impute_v2.3.2_x86_64_static.tgz` from `mathgen.stats.ox.ac.uk` (flaky — mirror it); copy `impute2` to `$OPT/bin` |

## R packages (into R's default site library, pinned via `devtools::install_version`)

`papaemmelab/docker-cgp:v1.1` installs these into
`/usr/local/lib/R/site-library` (R 3.2.3, the same R xenial's `r-base-core`
still provides); `.libPaths()[1]` picks them up with no `R_LIBS` set. It also
writes `/opt/bundle/.Rprofile` containing `library(methods)` — `Rscript` on
R 3.2 needs `methods` loaded explicitly (`R_PROFILE_USER` points at it).


CRAN: `RColorBrewer 1.1-2`, `VGAM 1.0-2`, `poweRlaw 0.60.3`, `stringr 1.2.0`,
`readr 1.1.1`, `ggplot2 2.2.1`, `doParallel 1.0.10`, `gridExtra 2.2.1`,
`gtools 3.5.0`.

Bioconductor 3.2 (source): `BiocGenerics 0.16.1`, `S4Vectors 0.8.1`,
`IRanges 2.4.1`, `GenomeInfoDb 1.6.1`, `zlibbioc 1.16.0`, `XVector 0.10.0`,
`GenomicRanges 1.22.1`, **`copynumber 1.10.0`** (the load-bearing one —
battenberg segmentation). Fetch from the Bioconductor 3.2 archive or vendor the
tarballs under `docker/`.

## The finalise patch

`papaemmelab/docker-cgp:v1.1` ships a modified
`Sanger/CGP/Battenberg/Implement.pm`: the "Cleanup other impute files" block in
`battenberg_finalise` (~line 627) is commented out. `finalise.nf` doesn't read
impute inputs afterwards, so it is almost certainly a no-op for this pipeline,
but the pipeline was reconstructed against the patched image. Apply
`docker/battenberg-1.4.0-finalise-cleanup.patch` after `make install`.

## Python

cgpBattenberg's habitat is python-less xenial, but `bin/*.py` here need Python
3.7+ (`from __future__ import annotations`). The `Dockerfile` adds a standalone
Python via `uv` plus `pandas`. A from-source build must do the same.
