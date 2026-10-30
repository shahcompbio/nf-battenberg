#!/usr/bin/env python3
"""Compute the Battenberg purity (rho) and ploidy (psi) from one segment.

Usage:
    rho_psi.py compute SUBCLONES CHROM STARTPOS MAJOR MINOR

The script reads the BAF and LogR of one segment from a ``*_subclones.txt``
file. SUBCLONES is the file that ``reorder_subclones.py`` writes. The script
then solves for rho and psi from the wanted major and minor allele copy
number. It prints ``<rho>\\t<psi>`` to standard output. The refitcn step
gives these values to ``battenberg_fit.R`` as the preset rho and psi. The
forcecn step does not use this script.

The closed-form solution comes from cgpBattenberg. gamma is 1 for sequencing
data (0.55 for array data).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

GAMMA = 1


def read_segment_baf_logr(
    subclones: Path, chromosome: str, start_position: int
) -> tuple[float, float]:
    """Return the BAF and LogR of one segment from a sub-clones file.

    :param subclones: Path to a ``*_subclones.txt`` file.
    :param chromosome: Segment chromosome, matched as a string.
    :param start_position: Segment start position.
    :raises FileNotFoundError: If ``subclones`` does not exist.
    :raises ValueError: If no row matches ``chromosome`` and
        ``start_position``.
    """
    if not subclones.is_file():
        raise FileNotFoundError(
            f"Sub-clones file '{subclones}' does not exist. Run the subclones "
            f"step first."
        )

    # Read chr as a string so chromosome "1" and "X" match the same way.
    # Battenberg writes an all-numeric chr column when no X segment exists.
    table = pd.read_csv(
        subclones, index_col=["chr", "startpos"], sep="\t", dtype={"chr": str}
    )
    try:
        row = table.loc[str(chromosome), int(start_position)]
        return float(row["BAF"]), float(row["LogR"])
    except (TypeError, KeyError) as error:
        raise ValueError(
            f"Segment chr={chromosome} startpos={start_position} is not in "
            f"'{subclones}'. Pick a segment listed in that file."
        ) from error


def compute_rho_psi(
    baf: float, logr: float, major_allele: int, minor_allele: int
) -> tuple[float, float]:
    """Solve for purity (rho) and ploidy (psi) from one known segment.

    :param baf: Segment B-allele frequency.
    :param logr: Segment log R ratio.
    :param major_allele: Wanted major allele copy number.
    :param minor_allele: Wanted minor allele copy number.
    :raises ValueError: If an allele count is negative, the solution divides
        by zero, rho falls outside ``[0, 1]``, or psi is negative. Each case
        means the chosen segment or allele counts do not fit. Pick different
        values.

    The Isabl ``BATTENBERG`` app mirrors this in
    ``apps/battenberg/utils.py:compute_rho_psi`` to reject bad ``refitcn``
    parameters before dispatch. Keep the two in step; a shared known-value
    test pins both.
    """
    if major_allele < 0 or minor_allele < 0:
        raise ValueError(
            f"major-allele ({major_allele}) and minor-allele ({minor_allele}) "
            f"must not be negative."
        )

    total = major_allele + minor_allele
    try:
        rho = (2 * baf - 1) / (2 * baf - baf * total - 1 + major_allele)
        psi = (rho * total + 2 - 2 * rho) / (2 ** (logr / GAMMA))
        psi = (psi - 2 * (1 - rho)) / rho
    except ZeroDivisionError as error:
        raise ValueError(
            f"major-allele {major_allele} and minor-allele {minor_allele} "
            f"divide by zero for this segment. Pick different allele counts."
        ) from error

    if not 0 <= rho <= 1:
        raise ValueError(
            f"Computed rho {rho} is outside [0, 1]. Pick a different segment "
            f"or different allele counts."
        )
    if psi < 0:
        raise ValueError(
            f"Computed psi {psi} is negative. Pick a different segment or "
            f"different allele counts."
        )
    return rho, psi


def main(argv: list[str] | None = None) -> None:
    """Run the ``compute`` sub-command."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    compute = sub.add_parser("compute")
    compute.add_argument("subclones", type=Path)
    compute.add_argument("chromosome")
    compute.add_argument("start_position", type=int)
    compute.add_argument("major_allele", type=int)
    compute.add_argument("minor_allele", type=int)

    args = parser.parse_args(argv)

    baf, logr = read_segment_baf_logr(
        args.subclones, args.chromosome, args.start_position
    )
    rho, psi = compute_rho_psi(baf, logr, args.major_allele, args.minor_allele)
    print(f"{rho}\t{psi}")


def _self_check() -> None:
    import tempfile

    # Values taken from a real cgpBattenberg run.
    rho, psi = compute_rho_psi(
        baf=0.50109134936727207,
        logr=-0.048720027871282198,
        major_allele=1,
        minor_allele=0,
    )
    assert abs(rho - 0.0043558898737729636) < 1e-9, rho
    assert abs(psi - 16.735948435726229) < 1e-6, psi

    with tempfile.TemporaryDirectory() as work_dir:
        subclones = Path(work_dir) / "t_subclones.txt"
        pd.DataFrame(
            [
                {"chr": 1, "startpos": 100, "BAF": 0.5, "LogR": -0.04},
                {"chr": "X", "startpos": 5, "BAF": 0.9, "LogR": 0.1},
            ]
        ).to_csv(subclones, sep="\t")
        assert read_segment_baf_logr(subclones, "1", 100) == (0.5, -0.04)
        assert read_segment_baf_logr(subclones, "X", 5) == (0.9, 0.1)
        try:
            read_segment_baf_logr(subclones, "9", 1)
        except ValueError as error:
            assert "is not in" in str(error)
        else:
            raise AssertionError("expected ValueError for a missing segment")

    for major, minor, reason in [
        (1, 1, "divide by zero"),
        (2, 2, "outside [0, 1]"),
        (2, -2, "must not be negative"),
    ]:
        try:
            compute_rho_psi(0.50109134936727207, -0.04872, major, minor)
        except ValueError as error:
            assert reason in str(error), str(error)
        else:
            raise AssertionError(f"expected ValueError for {major}/{minor}")

    print("rho_psi self-check passed.")


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--self-check"]:
        _self_check()
    else:
        main()
