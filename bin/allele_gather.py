#!/usr/bin/env python3
"""Concatenate per-bucket allele-count files into one per-chromosome file.

The allele-count step splits the loci of one chromosome into buckets. It
counts each bucket in a separate task. This script joins the bucket outputs
back together in bucket-number order (``counts.1.txt`` before
``counts.10.txt``).

Usage:
    allele_gather.py --output OUTPUT COUNTS [COUNTS ...]

COUNTS are the per-bucket ``counts.<n>.txt`` files. OUTPUT is the joined
``<sample>_alleleFrequencies_chr<n>.txt`` file.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path


def bucket_number(path: Path) -> int:
    """Return the ``<n>`` of a ``counts.<n>.txt`` bucket file."""
    return int(path.name.split(".")[1])


def gather(counts: list[Path], output: Path) -> None:
    """Concatenate ``counts`` into ``output`` in bucket-number order."""
    with output.open("wb") as out:
        for count_file in sorted(counts, key=bucket_number):
            with count_file.open("rb") as source:
                shutil.copyfileobj(source, out)


def main(argv: list[str] | None = None) -> None:
    """Gather the bucket files into one per-chromosome file."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("counts", nargs="+", type=Path)
    args = parser.parse_args(argv)

    gather(args.counts, args.output)


def _self_check() -> None:
    import tempfile

    with tempfile.TemporaryDirectory() as work_dir:
        work = Path(work_dir)
        # Bucket 10 must land after bucket 2, not after bucket 1.
        for bucket, text in [(1, "a\n"), (2, "b\n"), (10, "c\n")]:
            (work / f"counts.{bucket}.txt").write_text(text)

        output = work / "sample_alleleFrequencies_chr1.txt"
        gather(list(work.glob("counts.*.txt")), output)
        assert output.read_text() == "a\nb\nc\n", output.read_text()

    print("allele_gather self-check passed.")


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--self-check"]:
        _self_check()
    else:
        main()
