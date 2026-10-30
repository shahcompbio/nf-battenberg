#!/usr/bin/env python3
"""Render a genome-wide copy-number plot for one Battenberg solution.

The plot draws total, major, and minor copy number per segment across all
chromosomes laid end to end, from the ``nMaj1_A`` and ``nMin1_A`` columns of a
``*_subclones.txt`` file. Total copy number is ``nMaj1_A + nMin1_A``.

Usage:
    plot_genomewide_cn.py SUBCLONES [OUTPUT] [--label LABEL]

SUBCLONES is a solution's ``*_subclones.txt`` file. OUTPUT is the PNG to write;
it defaults to ``<prefix>_genomewide_cn.png`` next to SUBCLONES, where
``<prefix>`` is SUBCLONES without the ``_subclones.txt`` suffix. LABEL is a
second title line that names the solution (for example ``subclones_original``
or ``subclones_chr1_pos765595_maj2_min3``).
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

CHROMOSOME_ORDER = [str(c) for c in range(1, 23)] + ["X", "Y"]
_SUFFIX = "_subclones.txt"


def default_output(subclones: Path) -> Path:
    """Return the default PNG path for a ``*_subclones.txt`` file.

    :raises ValueError: If `subclones` does not end with ``_subclones.txt``.
    """
    if not subclones.name.endswith(_SUFFIX):
        raise ValueError(
            f"subclones file '{subclones}' must end with '{_SUFFIX}'. Pass a "
            "solution's subclones.txt file."
        )
    stem = subclones.name[: -len(_SUFFIX)]
    return subclones.with_name(f"{stem}_genomewide_cn.png")


def plot_genomewide_cn(
    subclones: Path, output: Path, label: str | None = None
) -> None:
    """Write the genome-wide copy-number plot for one solution.

    :param label: A second title line naming the solution. Defaults to the
        name of the directory that holds `subclones`.
    """
    # The container runs as a home-less UID. Keep the matplotlib cache local.
    os.environ.setdefault("MPLCONFIGDIR", os.getcwd())
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd

    segments = pd.read_csv(subclones, sep="\t", dtype={"chr": str})
    # Drop segments on contigs outside the standard chromosome set: this is a
    # whole-genome overview, not a full assembly browser.
    segments = segments[segments["chr"].isin(CHROMOSOME_ORDER)].copy()
    segments["chr"] = pd.Categorical(
        segments["chr"], categories=CHROMOSOME_ORDER, ordered=True
    )
    segments = segments.sort_values(["chr", "startpos"])
    segments["total"] = segments["nMaj1_A"] + segments["nMin1_A"]

    # Lay the chromosomes end to end on one x-axis. Each chromosome's offset is
    # the cumulative length of every chromosome before it.
    chrom_lengths = segments.groupby("chr", observed=True)["endpos"].max()
    offsets = chrom_lengths.cumsum().shift(fill_value=0)
    segments["x_start"] = segments["startpos"] + segments["chr"].map(offsets)
    segments["x_end"] = segments["endpos"] + segments["chr"].map(offsets)

    fig, ax = plt.subplots(figsize=(14, 4))
    for column, color in (
        ("total", "#000000"),
        ("nMaj1_A", "#d62728"),
        ("nMin1_A", "#1f77b4"),
    ):
        ax.hlines(
            segments[column],
            segments["x_start"],
            segments["x_end"],
            colors=color,
            linewidth=2,
            label=column,
        )

    for offset in offsets.iloc[1:]:
        ax.axvline(offset, color="lightgray", linewidth=0.5)

    # Label each chromosome at the center of its span, not the raw cumulative
    # genomic coordinate.
    chrom_centers = offsets + chrom_lengths / 2
    ax.set_xticks(chrom_centers.to_numpy())
    ax.set_xticklabels(chrom_centers.index.astype(str), fontsize=8)
    ax.set_xlim(0, (offsets + chrom_lengths).max())
    ax.set_xlabel("Chromosome")
    ax.set_ylabel("Copy number")

    prefix = subclones.name[: -len(_SUFFIX)]
    solution = label or subclones.resolve().parent.name
    ax.set_title(f"{prefix}\n{solution}")
    ax.legend(loc="upper right")
    fig.tight_layout()
    fig.savefig(output)
    plt.close(fig)


def main(argv: list[str] | None = None) -> None:
    """Render the plot from the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("subclones", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    parser.add_argument("--label")
    args = parser.parse_args(argv)

    output = args.output or default_output(args.subclones)
    plot_genomewide_cn(args.subclones, output, args.label)
    print(output)


def _self_check() -> None:
    import tempfile

    import pandas as pd

    with tempfile.TemporaryDirectory() as work_dir:
        solution = Path(work_dir) / "subclones_original"
        solution.mkdir()
        subclones = solution / "T1_subclones.txt"
        # The last chromosome 2 row is a masked segment: it draws nothing.
        pd.DataFrame(
            {
                "chr": ["1", "1", "2", "GL000191.1", "2"],
                "startpos": [0, 50_000_000, 0, 0, 80_000_000],
                "endpos": [50_000_000, 100_000_000, 80_000_000, 100, 90_000_000],
                "nMaj1_A": [1, 2, 1, 5, None],
                "nMin1_A": [1, 1, 0, 5, None],
            }
        ).to_csv(subclones, sep="\t", na_rep="NA")

        output = default_output(subclones)
        assert output.name == "T1_genomewide_cn.png", output
        plot_genomewide_cn(subclones, output)
        assert output.is_file(), output

    try:
        default_output(Path("not_a_solution.txt"))
    except ValueError:
        pass
    else:
        raise AssertionError("expected ValueError for a bad filename")

    print("plot_genomewide_cn self-check passed.")


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--self-check"]:
        _self_check()
    else:
        main()
