#!/usr/bin/env bash
# Build the FASTA and BAM indexes for the tests/mini dataset.
#
# Usage: bash tests/mini/build.sh [image-tag]   (default nf-battenberg:prod)
#
# samtools inside the image is 0.1.20, so `sort` takes an output prefix and
# `view` needs `-t` with the .fai to learn the reference lengths.
set -euo pipefail

img="${1:-nf-battenberg:prod}"
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$repo_root"

docker run --rm --platform=linux/amd64 -v "$PWD:/mnt" -w /mnt "$img" bash -c '
  set -eux
  samtools faidx tests/mini/reference.fa
  for x in tumour normal; do
    samtools view -bt tests/mini/reference.fa.fai -o tests/mini/_tmp.bam tests/mini/$x.sam
    samtools sort tests/mini/_tmp.bam tests/mini/$x
    samtools index tests/mini/$x.bam
    rm tests/mini/_tmp.bam
  done
'
