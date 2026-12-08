#!/usr/bin/env python3
"""Write the copy-number VCF of a Battenberg 3.0.0 solution.

The file has the layout of ``<tumour>_battenberg_cn.vcf.gz`` from
cgpBattenberg 1.4.0, which ``click_wgspost`` likely reads for its Circos plot.
There is one record for each segment of solution A, state 1, of the
subclones table:

    - POS is ``startpos - 1`` and INFO END is ``endpos``, as in 1.4.0.
    - TUMOUR is ``./.:TCN:MCN`` with ``TCN = nMaj1_A + nMin1_A`` and
      ``MCN = nMin1_A``. 1.4.0 wrote ``nMaj1_A`` as TCN, which is not
      correct.
    - NORMAL is ``./.:2:1``, or ``./.:1:0`` on chromosome X for a male
      sample.

REF is ``N``: with a symbolic ``<CNV>`` ALT the base gives no
information, so the script needs no reference FASTA. The header has no
``##contig`` and ``##reference`` lines for the same reason. Battenberg
masks some segments to NA copy number. The script skips these rows.

Usage:
    cn_vcf.py --subclones FILE --tumour-name T --normal-name N
        --out FILE.vcf [--male]
    cn_vcf.py --self-check
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path
from typing import IO

import pandas as pd

_COLUMNS = ["chr", "startpos", "endpos", "nMaj1_A", "nMin1_A"]

_HEADER = """\
##fileformat=VCFv4.1
##fileDate={date}
##source=nf-battenberg cn_vcf.py
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of this structural variant">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##ALT=<ID=CNV,Description="Copy number variable region">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=TCN,Number=1,Type=Integer,Description="Total copy number">
##FORMAT=<ID=MCN,Number=1,Type=Integer,Description="Minor allele copy number">
##SAMPLE=<ID=NORMAL,Platform=ILLUMINA,Protocol=WGS,SampleName={normal}>
##SAMPLE=<ID=TUMOUR,Platform=ILLUMINA,Protocol=WGS,SampleName={tumour}>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOUR
"""


def _chrom_key(chrom: str) -> tuple[int, int, str]:
    """Return a sort key that puts 1 to 22 in number order, then X, Y, the rest."""
    if chrom.isdigit():
        return (0, int(chrom), "")
    return (1, {"X": 0, "Y": 1}.get(chrom, 2), chrom)


def vcf_records(subclones: Path | IO[str], male: bool) -> list[str]:
    """Return the VCF data lines for solution A, state 1, of a subclones table.

    :param subclones: A rebuilt ``<tumour>_subclones.txt``. The script
        reads its columns by name, so it ignores the unnamed index column.
    :param male: Write normal copy number 1 on chromosome X.
    :returns: Tab-separated lines without a newline, sorted by chromosome
        and position, so ``tabix`` can index the compressed file.
    """
    table = pd.read_csv(
        subclones, sep="\t", usecols=_COLUMNS, dtype={"chr": str}
    ).dropna(subset=["nMaj1_A", "nMin1_A"])
    table["key"] = table["chr"].map(_chrom_key)
    table = table.sort_values(["key", "startpos"])

    records = []
    for row in table.itertuples():
        minor = int(row.nMin1_A)
        total = int(row.nMaj1_A) + minor
        normal = "./.:1:0" if male and row.chr == "X" else "./.:2:1"
        records.append(
            f"{row.chr}\t{int(row.startpos) - 1}\t.\tN\t<CNV>\t.\t.\t"
            f"SVTYPE=CNV;END={int(row.endpos)}\tGT:TCN:MCN\t"
            f"{normal}\t./.:{total}:{minor}"
        )
    return records


def main(argv: list[str] | None = None) -> None:
    """Write the copy-number VCF, uncompressed."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subclones", type=Path, required=True)
    parser.add_argument("--tumour-name", required=True)
    parser.add_argument("--normal-name", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--male", action="store_true")
    args = parser.parse_args(argv)

    header = _HEADER.format(
        date=time.strftime("%Y%m%d"),
        normal=args.normal_name,
        tumour=args.tumour_name,
    )
    records = vcf_records(args.subclones, args.male)
    args.out.write_text(header + "".join(f"{r}\n" for r in records))


def _self_check() -> None:
    import io

    # The rebuilt table has an unnamed index column first. The rows are
    # out of order, and one is a masked segment.
    subclones = (
        "\tchr\tstartpos\tendpos\tBAF\tnMaj1_A\tnMin1_A\tfrac1_A\n"
        "1\tX\t300\t400\t0.5\t1\t0\t1.0\n"
        "2\t10\t50\t90\t0.5\t2\t2\t1.0\n"
        "3\t2\t201\t300\t0.5\tNA\tNA\tNA\n"
        "4\t2\t100\t200\t0.5\t7\t0\t1.0\n"
    )
    records = vcf_records(io.StringIO(subclones), male=True)
    assert records == [
        "2\t99\t.\tN\t<CNV>\t.\t.\tSVTYPE=CNV;END=200\tGT:TCN:MCN\t./.:2:1\t./.:7:0",
        "10\t49\t.\tN\t<CNV>\t.\t.\tSVTYPE=CNV;END=90\tGT:TCN:MCN\t./.:2:1\t./.:4:2",
        "X\t299\t.\tN\t<CNV>\t.\t.\tSVTYPE=CNV;END=400\tGT:TCN:MCN\t./.:1:0\t./.:1:0",
    ], records
    records = vcf_records(io.StringIO(subclones), male=False)
    assert records[-1].endswith("\t./.:2:1\t./.:1:0")

    print("cn_vcf self-check passed.")


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["--self-check"]:
        _self_check()
    else:
        main()
