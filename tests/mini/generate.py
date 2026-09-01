#!/usr/bin/env python3
"""Generate a tiny synthetic dataset for a real nf-battenberg subclones run.

The ``subclones`` step scatters over chromosomes ``1..23``. This script
builds 23 short chromosomes with a few SNPs each. It also writes a
tumour and normal read pair and the five Battenberg reference panels.
Panel files are named ``_chr1`` to ``_chr23`` after the scatter index.
Their contents name the chromosomes ``1`` to ``22`` and then ``X``
(see ``chrom_label``). The tumour carries a copy-number gain on
chromosome 2. It carries a copy-number loss on chromosome 5.

Run from anywhere. The script writes every file next to itself, under
``tests/mini/``. Build the FASTA and BAM indexes afterwards with
``bash tests/mini/build.sh``.

Usage:
    python3 tests/mini/generate.py [--self-check]

``--self-check`` runs the internal assertions and writes nothing. Without it
the script regenerates the dataset. The random seed is fixed, so repeated
runs give identical files.
"""

from __future__ import annotations

import gzip
import random
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

SEED = 1000
CHROMS = list(range(1, 24))
CHROM_LEN = 30_000
FASTA_WIDTH = 60
SNP_POSITIONS = [500 + 1000 * i for i in range(30)]
READ_LEN = 100
SNP_OFFSET = 50            # The SNP sits this many bases into every read.
READS_PER_SNP = 20    # The chr5 loss keeps 0.6 of this, above the 10-read
                      # floor that RunBAFLogR and GetHaplotypedBAFs apply.
HAP_COLUMNS = 40
BASES = "ACGT"
GAIN_CHROM = 2
LOSS_CHROM = 5
OUT_DIR = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Snp:
    """One SNP: 1-based position, reference and alternate base, zygosity."""

    pos: int
    ref: str
    alt: str
    het: bool


def chrom_label(chrom: int) -> str:
    """Return the chromosome name to write inside the data files.

    cgpBattenberg names the panel files ``_chr1`` to ``_chr23`` after
    the scatter index. ASCAT matches rows against ``c(1:22, "X")``.
    Chromosome 23 must therefore read ``X`` in every data file. A
    numeric ``23`` gives ASCAT an empty table. ``split_genome`` then
    does not terminate.
    """
    return "X" if chrom == 23 else str(chrom)


def random_bases(rng: random.Random, count: int) -> str:
    """Return a random DNA string of the given length."""
    return "".join(rng.choice(BASES) for _ in range(count))


def build_reference(rng: random.Random) -> dict[int, str]:
    """Return one random sequence per chromosome, keyed by number."""
    return {chrom: random_bases(rng, CHROM_LEN) for chrom in CHROMS}


def build_snps(reference: Mapping[int, str]) -> dict[int, list[Snp]]:
    """Return the SNP list for each chromosome.

    Every even-indexed SNP is heterozygous in the normal sample. The others
    match the reference on both alleles.
    """
    snps: dict[int, list[Snp]] = {}
    for chrom in CHROMS:
        seq = reference[chrom]
        chrom_snps: list[Snp] = []
        for index, pos in enumerate(SNP_POSITIONS):
            ref = seq[pos - 1]
            alt = BASES[(BASES.index(ref) + 1) % 4]
            chrom_snps.append(Snp(pos, ref, alt, index % 2 == 0))
        snps[chrom] = chrom_snps
    return snps


def tumour_profile(chrom: int, snp_index: int) -> tuple[float, float]:
    """Return the tumour coverage multiplier and B-allele fraction for a SNP.

    ``chr2`` carries a copy-number gain, ``chr5`` a loss. Every other
    chromosome matches the normal sample: full coverage and a balanced
    heterozygous fraction.
    """
    if chrom == GAIN_CHROM:
        return 1.3, 0.33 if snp_index % 4 == 0 else 0.67
    if chrom == LOSS_CHROM:
        return 0.6, 0.2 if snp_index % 4 == 0 else 0.8
    return 1.0, 0.5


def base_column(base: str) -> int:
    """Return the 1-based column of a base in the A, C, G, T order."""
    return BASES.index(base) + 1


def write_fasta(path: Path, reference: Mapping[int, str]) -> None:
    """Write the reference as FASTA with 60-base lines."""
    with path.open("w") as handle:
        for chrom in CHROMS:
            handle.write(f">{chrom_label(chrom)}\n")
            seq = reference[chrom]
            for start in range(0, len(seq), FASTA_WIDTH):
                handle.write(seq[start : start + FASTA_WIDTH] + "\n")


def sam_read_lines(
    chrom: int,
    seq: str,
    snp: Snp,
    n_reads: int,
    n_alt: int,
) -> list[str]:
    """Return the SAM lines for one SNP.

    Every read is 100M, MAPQ 60, and starts so the SNP lands at read offset
    50. The first ``n_alt`` reads carry the alternate base. The FLAG
    alternates between 0 and 16.
    """
    start = snp.pos - SNP_OFFSET
    window = seq[start - 1 : start - 1 + READ_LEN]
    lines: list[str] = []
    for k in range(n_reads):
        base = snp.alt if k < n_alt else snp.ref
        read = window[:SNP_OFFSET] + base + window[SNP_OFFSET + 1 :]
        fields = [
            f"r{chrom}_{snp.pos}_{k}", "16" if k % 2 else "0",
            chrom_label(chrom), str(start), "60", "100M",
            "*", "0", "0", read, "I" * READ_LEN, "RG:Z:mini",
        ]
        lines.append("\t".join(fields))
    return lines


def write_sam(
    path: Path,
    sample: str,
    reference: Mapping[int, str],
    snps: Mapping[int, Sequence[Snp]],
    is_tumour: bool,
) -> None:
    """Write a coordinate-sorted SAM with about 30 reads over every SNP."""
    with path.open("w") as handle:
        handle.write("@HD\tVN:1.0\tSO:coordinate\n")
        for chrom in CHROMS:
            handle.write(f"@SQ\tSN:{chrom_label(chrom)}\tLN:{CHROM_LEN}\n")
        handle.write(f"@RG\tID:mini\tSM:{sample}\tPL:ILLUMINA\tLB:mini\n")
        for chrom in CHROMS:
            seq = reference[chrom]
            for index, snp in enumerate(snps[chrom]):
                mult, baf = (
                    tumour_profile(chrom, index) if is_tumour else (1.0, 0.5)
                )
                n_reads = round(READS_PER_SNP * mult)
                n_alt = round(n_reads * baf) if snp.het else 0
                for line in sam_read_lines(chrom, seq, snp, n_reads, n_alt):
                    handle.write(line + "\n")


def write_loci(directory: Path, snps: Mapping[int, Sequence[Snp]]) -> None:
    """Write the 1000 Genomes loci files: ``<chrom>\\t<pos>``, no header."""
    for chrom in CHROMS:
        rows = [f"{chrom_label(chrom)}\t{snp.pos}" for snp in snps[chrom]]
        path = directory / f"1000genomesloci2012_chr{chrom}.txt"
        path.write_text("\n".join(rows) + "\n")


def write_alleles(directory: Path, snps: Mapping[int, Sequence[Snp]]) -> None:
    """Write the 1000 Genomes allele files read by ``GetBAFLogR.R``.

    Columns are ``position``, ``a0``, ``a1``. ``a0`` and ``a1`` are 1-based
    base columns in the A, C, G, T order, which is how the R script indexes
    the allele-count table.
    """
    for chrom in CHROMS:
        rows = ["position\ta0\ta1"]
        rows += [
            f"{snp.pos}\t{base_column(snp.ref)}\t{base_column(snp.alt)}"
            for snp in snps[chrom]
        ]
        path = directory / f"1000genomesAlleles2012_chr{chrom}.txt"
        path.write_text("\n".join(rows) + "\n")


def write_impute_panel(
    directory: Path,
    snps: Mapping[int, Sequence[Snp]],
    rng: random.Random,
) -> None:
    """Write the impute2 legend, hap, and map files, one set per chromosome."""
    for chrom in CHROMS:
        legend = ["id position a0 a1"]
        legend += [
            f"{chrom_label(chrom)}:{s.pos} {s.pos} {s.ref} {s.alt}"
            for s in snps[chrom]
        ]
        (directory / f"chr{chrom}.legend").write_text("\n".join(legend) + "\n")

        hap_rows: list[str] = []
        for snp in snps[chrom]:
            freq = 0.5 if snp.het else 0.02
            cells = [
                "1" if rng.random() < freq else "0"
                for _ in range(HAP_COLUMNS)
            ]
            hap_rows.append(" ".join(cells))
        (directory / f"chr{chrom}.hap").write_text("\n".join(hap_rows) + "\n")

        map_rows = ["position COMBINED_rate(cM/Mb) Genetic_Map(cM)"]
        map_rows += [
            f"{pos} 1.0 {pos / 1e6:.6f}"
            for pos in (1, 7500, 15000, 22500, CHROM_LEN)
        ]
        (directory / f"chr{chrom}.map").write_text("\n".join(map_rows) + "\n")


def write_impute_info(path: Path) -> None:
    """Write ``impute_info.txt``: one tab-separated row per chromosome.

    The file has no header. Column order matches ``RunImpute.R``: chromosome
    number, legend, genetic map, haplotypes, start, end, PAR flag. The PAR
    flag is 1 so a ``--sex MALE`` run keeps every chromosome. ``RunImpute.R``
    drops rows with a PAR flag of 0 for a male sample.
    """
    rows = [
        f"{chrom}\timpute/chr{chrom}.legend\timpute/chr{chrom}.map"
        f"\timpute/chr{chrom}.hap\t1\t{CHROM_LEN}\t1"
        for chrom in CHROMS
    ]
    path.write_text("\n".join(rows) + "\n")


def write_probloci(path: Path) -> None:
    """Write a gzipped problem-loci table with no row that matches the data."""
    # Force the gzip mtime to 0 so every run writes an identical file.
    with gzip.GzipFile(filename=path, mode="wb", mtime=0) as handle:
        handle.write(b"Chr\tPos\n99\t1\n")


def generate() -> None:
    """Generate every file for the tests/mini dataset."""
    rng = random.Random(SEED)
    loci_dir = OUT_DIR / "1000genomesloci"
    impute_dir = OUT_DIR / "impute"
    loci_dir.mkdir(exist_ok=True)
    impute_dir.mkdir(exist_ok=True)

    reference = build_reference(rng)
    snps = build_snps(reference)

    write_fasta(OUT_DIR / "reference.fa", reference)
    write_sam(OUT_DIR / "tumour.sam", "tumour", reference, snps, True)
    write_sam(OUT_DIR / "normal.sam", "normal", reference, snps, False)
    write_loci(loci_dir, snps)
    write_alleles(loci_dir, snps)
    write_impute_panel(impute_dir, snps, rng)
    write_impute_info(impute_dir / "impute_info.txt")
    write_probloci(OUT_DIR / "probloci.txt.gz")
    (OUT_DIR / "ignored-contigs.txt").write_text("")

    print(f"wrote dataset to {OUT_DIR}")


def _self_check() -> None:
    rng = random.Random(SEED)
    reference = build_reference(rng)
    snps = build_snps(reference)

    assert all(len(s) == CHROM_LEN for s in reference.values())
    assert [chrom_label(c) for c in (1, 22, 23)] == ["1", "22", "X"]

    # A heterozygous SNP puts the alt base at read offset 50 in about half
    # the reads. A homozygous-reference SNP never does.
    het = next(s for s in snps[1] if s.het)
    hom = next(s for s in snps[1] if not s.het)
    half = READS_PER_SNP // 2
    het_lines = sam_read_lines(1, reference[1], het, READS_PER_SNP, half)
    hom_lines = sam_read_lines(1, reference[1], hom, READS_PER_SNP, 0)
    assert all(len(ln.split("\t")[9]) == READ_LEN for ln in het_lines)
    het_alt = sum(ln.split("\t")[9][SNP_OFFSET] == het.alt for ln in het_lines)
    assert het_alt == half, het_alt
    assert all(
        ln.split("\t")[9][SNP_OFFSET] == hom.ref for ln in hom_lines
    )

    # The tumour gain and loss change coverage but keep it positive.
    gain = round(READS_PER_SNP * tumour_profile(GAIN_CHROM, 0)[0])
    loss = round(READS_PER_SNP * tumour_profile(LOSS_CHROM, 0)[0])
    assert gain > READS_PER_SNP > loss > 0, (gain, loss)

    print("generate self-check passed.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-check"]:
        _self_check()
    else:
        generate()
