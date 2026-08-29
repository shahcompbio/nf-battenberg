#!/usr/bin/env python3
"""Build the Caveman copy-number inputs from a cgpBattenberg finalise run.

Writes three files that Caveman needs:

    - CAVEMAN_NCONTAMINATION.txt: the normal-sample contamination, which is
      ``1 - purity``. purity is column 1 of the ``FRAC_GENOME`` row of the
      rho-and-psi file.
    - <tumour>_caveman_tumour_cn_input.txt: per-segment total copy number for
      the tumour, from the battenberg CN VCF.
    - <tumour>_caveman_normal_cn_input.txt: per-segment total copy number for
      the normal.

For a male sample, cgpBattenberg does not call chrX. Pass --chrx-cn with the
output of ``calc_chrX_cn.R`` to append chrX segments. The normal chrX copy
number is forced to 1.

Usage:
    caveman_cn_inputs.py --battenberg-cn-vcf VCF --rho-psi FILE
        --out-ncontamination FILE --out-tumour FILE --out-normal FILE
        [--chrx-cn FILE]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

# Columns of the battenberg CN VCF, 0-indexed: CHROM, POS, ..., INFO(7),
# NORMAL sample(9), TUMOUR sample(10).
_CHROM, _POS, _INFO, _NORMAL, _TUMOUR = 0, 1, 7, 9, 10


def read_purity(rho_psi_file: Path) -> float:
    """Return the sample purity from the ``FRAC_GENOME`` row of a rho-psi file.

    :param rho_psi_file: Path to a cgpBattenberg ``*_rho_and_psi.txt`` file.
        The first data column of that file has no header, so pandas reads it
        as the row index. Purity is then the ``rho`` column.
    """
    table = pd.read_csv(rho_psi_file, sep="\t")
    return float(table.loc["FRAC_GENOME", "rho"])


def segment_copy_number(vcf: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return the tumour and normal per-segment total copy-number tables.

    :param vcf: Path to a ``<tumour>_battenberg_cn.vcf.gz`` file.
    :returns: A pair of frames, each with columns chromosome, start, end and
        total copy number. The start is the VCF POS plus one.
    """
    calls = pd.read_csv(vcf, comment="#", sep="\t", header=None)

    segments = pd.DataFrame()
    segments["chrom"] = calls[_CHROM]
    segments["start"] = calls[_POS] + 1
    segments["end"] = calls[_INFO].apply(lambda info: info.split("END=")[1])

    tumour = segments.copy()
    tumour["cn"] = calls[_TUMOUR].apply(
        lambda field: str(sum(int(x) for x in field.split(":")[1:3]))
    )
    normal = segments.copy()
    normal["cn"] = calls[_NORMAL].apply(
        lambda field: str(int(field.split(":")[1]))
    )
    return tumour, normal


def append_chrx(
    tumour: pd.DataFrame, normal: pd.DataFrame, chrx_cn: Path
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Append male chrX segments to the tumour and normal tables.

    :param chrx_cn: Path to the ``calc_chrX_cn.R`` output. It has four
        columns: chromosome, start, end, copy number.
    :returns: The tumour and normal tables with chrX removed and then
        re-added. The normal chrX copy number is set to 1.
    """
    tumour = tumour[tumour["chrom"] != "X"]
    normal = normal[normal["chrom"] != "X"]

    chrx = pd.read_csv(
        chrx_cn, sep="\t", header=None, names=["chrom", "start", "end", "cn"],
        dtype=str,
    )
    tumour = pd.concat([tumour, chrx], ignore_index=True)

    normal_chrx = chrx.copy()
    normal_chrx["cn"] = "1"
    normal = pd.concat([normal, normal_chrx], ignore_index=True)
    return tumour, normal


def main(argv: list[str] | None = None) -> None:
    """Write the normal contamination and the two copy-number input files."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--battenberg-cn-vcf", type=Path, required=True)
    parser.add_argument("--rho-psi", type=Path, required=True)
    parser.add_argument("--out-ncontamination", type=Path, required=True)
    parser.add_argument("--out-tumour", type=Path, required=True)
    parser.add_argument("--out-normal", type=Path, required=True)
    parser.add_argument("--chrx-cn", type=Path)
    args = parser.parse_args(argv)

    contamination = 1 - read_purity(args.rho_psi)
    args.out_ncontamination.write_text(f"{contamination:.5f}")

    tumour, normal = segment_copy_number(args.battenberg_cn_vcf)
    if args.chrx_cn is not None:
        tumour, normal = append_chrx(tumour, normal, args.chrx_cn)

    tumour.to_csv(args.out_tumour, sep="\t", header=False, index=False)
    normal.to_csv(args.out_normal, sep="\t", header=False, index=False)


def _self_check() -> None:
    import io

    rho_psi = io.StringIO(
        "rho\tpsi\tploidy\tdistance\tis.best\n"
        "ASCAT\t0.91\t2.1\t2.03\tNA\tNA\n"
        "FRAC_GENOME\t0.90272\t2.1528\t2.08\t0.63\tFALSE\n"
    )
    assert abs(pd.read_csv(rho_psi, sep="\t").loc["FRAC_GENOME", "rho"]
               - 0.90272) < 1e-9

    vcf = io.StringIO(
        "##fileformat=VCFv4.1\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOUR\n"
        "1\t100\t.\t.\t.\t.\t.\tEND=200\tGT:X:Y\t0:2:0\t0:3:1\n"
        "X\t300\t.\t.\t.\t.\t.\tEND=400\tGT:X:Y\t0:1:0\t0:2:2\n"
    )
    calls = pd.read_csv(vcf, comment="#", sep="\t", header=None)
    assert calls.loc[0, _INFO].split("END=")[1] == "200"
    # tumour CN of row 0 = 3 + 1 = 4; normal CN = 2.
    assert str(sum(int(x) for x in calls.loc[0, _TUMOUR].split(":")[1:3])) == "4"
    assert str(int(calls.loc[0, _NORMAL].split(":")[1])) == "2"

    print("caveman_cn_inputs self-check passed.")


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--self-check"]:
        _self_check()
    else:
        main()
