#!/usr/bin/env python3
"""Concatenate per-bucket allele-count files into one per-chromosome file.

The allele-count step splits the loci of one chromosome into buckets and
counts each bucket in a separate task. This script joins the bucket outputs
back together in natural bucket order (``counts.1.txt`` before
``counts.10.txt``).

Usage:
    allele_gather.py --output OUTPUT [--progress-file PATH] COUNTS [COUNTS ...]

COUNTS are the per-bucket ``counts.<n>.txt`` files. OUTPUT is the joined
``<sample>_alleleFrequencies_chr<n>.txt`` file. --progress-file, when given,
is created empty. cgpBattenberg reads it as a "this chromosome is done"
marker and skips its own allele counting.
"""

from __future__ import annotations

import argparse
import re
import shutil
from pathlib import Path


def natural_key(path: Path) -> list[object]:
    """Return a sort key that orders embedded numbers by value, not by text."""
    return [
        int(part) if part.isdigit() else part
        for part in re.findall(r"[^0-9]|[0-9]+", path.name)
    ]


def gather(counts: list[Path], output: Path) -> None:
    """Concatenate ``counts`` into ``output`` in natural filename order."""
    with output.open("wb") as out:
        for count_file in sorted(counts, key=natural_key):
            with count_file.open("rb") as source:
                shutil.copyfileobj(source, out)


def main(argv: list[str] | None = None) -> None:
    """Gather the bucket files, then create the progress marker if asked."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--progress-file", type=Path)
    parser.add_argument("counts", nargs="+", type=Path)
    args = parser.parse_args(argv)

    gather(args.counts, args.output)

    if args.progress_file is not None:
        args.progress_file.parent.mkdir(parents=True, exist_ok=True)
        args.progress_file.touch()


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
