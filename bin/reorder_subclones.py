#!/usr/bin/env python3
"""Reorder the sub-clones in a cgpBattenberg ``*_subclones.txt`` file.

cgpBattenberg lists the two sub-clones of a copy-number segment in a random
order. This script rewrites each of the solution blocks ``A`` to ``F`` so the
sub-clone with the larger cell fraction comes first. For every row where
``frac2_<solution> > frac1_<solution>`` it swaps the ``nMaj1``/``nMaj2``,
``nMin1``/``nMin2`` and ``frac1``/``frac2`` values.

Usage:
    reorder_subclones.py INPUT OUTPUT

INPUT and OUTPUT are tab-separated ``*_subclones.txt`` paths. INPUT is not
modified.
"""

from __future__ import annotations

import argparse
import sys

import pandas as pd

SOLUTIONS = ("A", "B", "C", "D", "E", "F")


def reorder_subclones(subclones: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of ``subclones`` with the larger-fraction sub-clone first.

    :param subclones: A cgpBattenberg sub-clones table. Every column is read
        as a string. The ``frac1_*`` and ``frac2_*`` columns must be numeric.
    """
    out = subclones.copy()
    for solution in SOLUTIONS:
        frac1, frac2 = f"frac1_{solution}", f"frac2_{solution}"
        out[frac1] = out[frac1].astype(float)
        out[frac2] = out[frac2].astype(float)

        swap = out[frac2] > out[frac1]
        for col1, col2 in (
            (f"nMaj1_{solution}", f"nMaj2_{solution}"),
            (f"nMin1_{solution}", f"nMin2_{solution}"),
            (frac1, frac2),
        ):
            out.loc[swap, [col1, col2]] = out.loc[swap, [col2, col1]].values
    return out


def main(argv: list[str] | None = None) -> None:
    """Read the input file, reorder the sub-clones, write the output file."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output")
    args = parser.parse_args(argv)

    subclones = pd.read_csv(args.input, sep="\t", dtype=str)

    # cgpBattenberg writes the segment key as an unnamed first column.
    subclones = subclones.rename(columns={"Unnamed: 0": ""})

    reorder_subclones(subclones).to_csv(
        args.output, sep="\t", na_rep="NA", index=False
    )


def _self_check() -> None:
    # Solution A row 0 needs a swap (0.7 > 0.3), row 1 does not (0.1 < 0.9).
    frame = pd.DataFrame(
        {
            "nMaj1_A": ["1", "2"],
            "nMaj2_A": ["2", "1"],
            "nMin1_A": ["0", "1"],
            "nMin2_A": ["1", "0"],
            "frac1_A": ["0.3", "0.9"],
            "frac2_A": ["0.7", "0.1"],
        }
    )
    for solution in SOLUTIONS[1:]:
        for prefix in ("nMaj1", "nMaj2", "nMin1", "nMin2", "frac1", "frac2"):
            frame[f"{prefix}_{solution}"] = ["0", "0"]

    result = reorder_subclones(frame)
    # Row 0 swaps, row 1 does not.
    assert result["nMaj1_A"].tolist() == ["2", "2"]
    assert result["nMin1_A"].tolist() == ["1", "1"]
    assert result["frac1_A"].tolist() == [0.7, 0.9]
    assert result["frac2_A"].tolist() == [0.3, 0.1]
    print("reorder_subclones self-check passed.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-check"]:
        _self_check()
    else:
        main()
