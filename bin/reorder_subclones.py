#!/usr/bin/env python3
"""Write a Battenberg ``*_subclones.txt`` file with the larger sub-clone first.

INPUT is the ``<t>_copynumber_extended.txt`` file that Battenberg 3.0.0
writes. That file has 67 named columns and no index column. INPUT can also be
a file that already has the unnamed index column. Battenberg lists the two
sub-clones of a copy-number segment in a random order. This script rewrites
each of the solution blocks ``A`` to ``F`` so the sub-clone with the larger
cell fraction comes first. For every row where
``frac2_<solution> > frac1_<solution>`` it swaps the ``nMaj1``/``nMaj2``,
``nMin1``/``nMin2`` and ``frac1``/``frac2`` values. A masked segment has
``NA`` copy numbers and fractions. The script does not change a masked row.

OUTPUT has a 1-based index column with an empty header cell, 68 fields in
total. This is the layout of the cgpBattenberg 1.4.0 ``*_subclones.txt``
file. The Isabl result keys, ``rho_psi.py compute`` and the Isabl app
validator read that layout.

Usage:
    reorder_subclones.py INPUT OUTPUT

INPUT is not modified.
"""

from __future__ import annotations

import argparse
import sys

import pandas as pd

SOLUTIONS = ("A", "B", "C", "D", "E", "F")


def reorder_subclones(subclones: pd.DataFrame) -> pd.DataFrame:
    """Return a copy of ``subclones`` with the larger-fraction sub-clone first.

    :param subclones: A Battenberg sub-clones table. Every column is read
        as a string. The ``frac1_*`` and ``frac2_*`` columns must be numeric
        or ``NA``.
    """
    out = subclones.copy()
    for solution in SOLUTIONS:
        frac1, frac2 = f"frac1_{solution}", f"frac2_{solution}"
        out[frac1] = out[frac1].astype(float)
        out[frac2] = out[frac2].astype(float)

        # A comparison with NaN is False, so a masked row never swaps.
        swap = out[frac2] > out[frac1]
        for col1, col2 in (
            (f"nMaj1_{solution}", f"nMaj2_{solution}"),
            (f"nMin1_{solution}", f"nMin2_{solution}"),
            (frac1, frac2),
        ):
            out.loc[swap, [col1, col2]] = out.loc[swap, [col2, col1]].values
    return out


def write_subclones(subclones: pd.DataFrame, output: str) -> None:
    """Write ``subclones`` with a 1-based index column and an empty header."""
    if "Unnamed: 0" in subclones.columns:
        subclones = subclones.set_index("Unnamed: 0")
    else:
        subclones = subclones.set_axis(range(1, len(subclones) + 1))
    subclones.to_csv(output, sep="\t", na_rep="NA", index_label="")


def main(argv: list[str] | None = None) -> None:
    """Read the input file, reorder the sub-clones, write the output file."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output")
    args = parser.parse_args(argv)

    subclones = pd.read_csv(args.input, sep="\t", dtype=str)
    write_subclones(reorder_subclones(subclones), args.output)


def _self_check() -> None:
    import tempfile
    from pathlib import Path

    # Solution A: row 0 swaps (0.7 > 0.3), row 1 does not (0.1 < 0.9) and
    # row 2 is a masked segment.
    frame = pd.DataFrame(
        {
            "chr": ["1", "1", "X"],
            "startpos": ["100", "200", "300"],
            "nMaj1_A": ["1", "2", None],
            "nMaj2_A": ["2", "1", None],
            "nMin1_A": ["0", "1", None],
            "nMin2_A": ["1", "0", None],
            "frac1_A": ["0.3", "0.9", None],
            "frac2_A": ["0.7", "0.1", None],
        }
    )
    for solution in SOLUTIONS[1:]:
        for prefix in ("nMaj1", "nMaj2", "nMin1", "nMin2", "frac1", "frac2"):
            frame[f"{prefix}_{solution}"] = ["0", "0", None]
    # Pad to the 67 columns of a 3.0.0 extended file.
    for i in range(67 - len(frame.columns)):
        frame[f"pad{i}"] = ["0", "0", None]

    result = reorder_subclones(frame)
    assert result["nMaj1_A"].tolist()[:2] == ["2", "2"]
    assert result["nMin1_A"].tolist()[:2] == ["1", "1"]
    assert result["frac1_A"].tolist()[:2] == [0.7, 0.9]
    assert result["frac2_A"].tolist()[:2] == [0.3, 0.1]
    assert result.iloc[2, 2:].isna().all()

    with tempfile.TemporaryDirectory() as work_dir:
        extended = Path(work_dir) / "t_copynumber_extended.txt"
        once = Path(work_dir) / "once.txt"
        twice = Path(work_dir) / "twice.txt"
        frame.to_csv(extended, sep="\t", na_rep="NA", index=False)
        main([str(extended), str(once)])
        # A second pass reads the index column and keeps it.
        main([str(once), str(twice)])
        for path in (once, twice):
            lines = path.read_text().splitlines()
            fields = [line.split("\t") for line in lines]
            assert [len(f) for f in fields] == [68] * 4, path
            assert fields[0][0] == "" and fields[0][1] == "chr", fields[0]
            assert [f[0] for f in fields[1:]] == ["1", "2", "3"], path
            assert fields[3][3:] == ["NA"] * 65, fields[3]
        assert once.read_text() == twice.read_text()
    print("reorder_subclones self-check passed.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-check"]:
        _self_check()
    else:
        main()
