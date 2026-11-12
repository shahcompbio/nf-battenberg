#!/usr/bin/env python3
"""Build the Caveman copy-number inputs from a Battenberg 3.0.0 solution.

Writes three files that Caveman needs:

    - CAVEMAN_NCONTAMINATION.txt: the normal-sample contamination, which is
      ``1 - purity``. purity is column 1 of the ``FRAC_GENOME`` row of the
      rho-and-psi file.
    - <tumour>_caveman_tumour_cn_input.txt: per-segment total copy number
      for the tumour, ``nMaj1_A + nMin1_A`` of the subclones table.
    - <tumour>_caveman_normal_cn_input.txt: the same segments with copy
      number 2, or 1 on chromosome X for a male sample.

Battenberg masks some segments to NA copy number. The script skips these
rows in both copy-number files. For a male sample, ``callChrXsubclones``
writes the chromosome X rows of the subclones table.

Usage:
    caveman_cn_inputs.py --subclones FILE --rho-psi FILE
        --out-ncontamination FILE --out-tumour FILE --out-normal FILE
        [--male]
    caveman_cn_inputs.py --self-check
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import IO

import pandas as pd

_COLUMNS = ["chr", "startpos", "endpos", "nMaj1_A", "nMin1_A"]


def read_purity(rho_psi_file: Path | IO[str]) -> float:
    """Return the sample purity from the ``FRAC_GENOME`` row of a rho-psi file.

    :param rho_psi_file: A ``*_rho_and_psi.txt`` file. The first data
        column of that file has no header, so pandas reads it as the row
        index. Purity is then the ``rho`` column.
    """
    table = pd.read_csv(rho_psi_file, sep="\t")
    return float(table.loc["FRAC_GENOME", "rho"])


def segment_copy_number(
    subclones: Path | IO[str], male: bool
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return the tumour and normal per-segment total copy-number tables.

    :param subclones: A rebuilt ``<tumour>_subclones.txt``. The script
        reads its columns by name, so it ignores the unnamed index column.
    :param male: Set the normal copy number on chromosome X to 1.
    :returns: A pair of frames, each with columns chromosome, start, end
        and total copy number. Rows with NA copy number are not included.
    """
    table = pd.read_csv(
        subclones, sep="\t", usecols=_COLUMNS, dtype={"chr": str}
    ).dropna(subset=["nMaj1_A", "nMin1_A"])

    tumour = table[["chr", "startpos", "endpos"]].astype(
        {"startpos": int, "endpos": int}
    )
    normal = tumour.copy()
    tumour["cn"] = (table["nMaj1_A"] + table["nMin1_A"]).astype(int)
    normal["cn"] = 2
    if male:
        normal.loc[normal["chr"] == "X", "cn"] = 1
    return tumour, normal


def main(argv: list[str] | None = None) -> None:
    """Write the normal contamination and the two copy-number input files."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subclones", type=Path, required=True)
    parser.add_argument("--rho-psi", type=Path, required=True)
    parser.add_argument("--out-ncontamination", type=Path, required=True)
    parser.add_argument("--out-tumour", type=Path, required=True)
    parser.add_argument("--out-normal", type=Path, required=True)
    parser.add_argument("--male", action="store_true")
    args = parser.parse_args(argv)

    contamination = 1 - read_purity(args.rho_psi)
    args.out_ncontamination.write_text(f"{contamination:.5f}")

    tumour, normal = segment_copy_number(args.subclones, args.male)
    tumour.to_csv(args.out_tumour, sep="\t", header=False, index=False)
    normal.to_csv(args.out_normal, sep="\t", header=False, index=False)


def _self_check() -> None:
    import io

    rho_psi = io.StringIO(
        "rho\tpsi\tploidy\tdistance\tis.best\n"
        "ASCAT\t0.91\t2.1\t2.03\tNA\tNA\n"
        "FRAC_GENOME\t0.90272\t2.1528\t2.08\t0.63\tFALSE\n"
    )
    assert abs(read_purity(rho_psi) - 0.90272) < 1e-9

    # The rebuilt table has an unnamed index column first. Row 2 is a
    # masked segment.
    subclones = (
        "\tchr\tstartpos\tendpos\tBAF\tnMaj1_A\tnMin1_A\tfrac1_A\n"
        "1\t1\t100\t200\t0.5\t3\t1\t1.0\n"
        "2\t1\t201\t300\t0.5\tNA\tNA\tNA\n"
        "3\tX\t300\t400\t0.5\t1\t0\t1.0\n"
    )
    tumour, normal = segment_copy_number(io.StringIO(subclones), male=True)
    assert tumour.values.tolist() == [["1", 100, 200, 4], ["X", 300, 400, 1]]
    assert normal["cn"].tolist() == [2, 1]
    _, normal = segment_copy_number(io.StringIO(subclones), male=False)
    assert normal["cn"].tolist() == [2, 2]

    print("caveman_cn_inputs self-check passed.")


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--self-check"]:
        _self_check()
    else:
        main()
