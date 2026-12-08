#!/usr/bin/env bash
# Runs the real BATTENBERG_CORE, REFIT_CN (forcecn and refitcn) and FINALISE
# scripts in the 3.0.0 image on the first 20 Mb of chr18 from the local chr18
# run, and checks what the pipeline adds on top of upstream: the rebuilt
# 68-field subclones table, refit around a preset, finalise publishing the
# accepted solution, the Caveman inputs. About one minute in total.
#
# Usage: tests/mock/run.sh [CHR18_WORK_DIR] [OUT_DIR]
# Needs JAVA_HOME, nextflow, Docker and the ghcr.io/shahcompbio/nf-battenberg:3.0.0 image.
set -euo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
src=${1:-$repo/../../data/battenberg3_chr18/work}
out=${2:-$repo/../../data/battenberg3_validate/mock_fit}
t=IID_H216466_T01_01_WG01
py=${PYTHON:-python3}

# Fixture: slice the inputs once. The source folder is only read.
mkdir -p "$out/input/impute" "$out/base" "$out/chr18_out"
cd "$out"
for f in _mutantBAF.tab _mutantLogR_gcCorrected.tab _alleleCounts.tab _chr18_heterozygousMutBAFs_haplotyped.txt; do
    [ -s "input/$t$f" ] || awk -F'\t' 'NR == 1 || ($1 == "18" && $2 < 20000000)' "$src/$t$f" > "input/$t$f"
done
printf '18\timpute/x.legend\timpute/x.map\timpute/x.hap.gz\t0\t80000000\t1\n' > input/impute/impute_info.txt
ln -sf ../input/"$t"_mutantBAF.tab ../input/"$t"_mutantLogR_gcCorrected.tab ../input/"$t"_alleleCounts.tab base/
ln -sf ../input/"$t"_chr18_heterozygousMutBAFs_haplotyped.txt chr18_out/
rm -rf subclones forcecn refitcn finalise refit_prior work .nextflow*

common=(-c "$repo/tests/mock/mock.config" --bin_dir "$repo/bin" --refdir "$out/input" --sex MALE)
bams=(--tumor_bam "$repo/tests/mock/T01.bam" --normal_bam "$repo/tests/mock/N01.bam")

nextflow -q run "$repo/tests/mock/core.nf" "${common[@]}" -output-dir "$out/subclones" \
    --tumor_name $t --normal_name IID_H216466_N01_01_WG01 --base "$out/base" --chrom_dir "$out/chr18_out"
nextflow -q run "$repo/main.nf" "${common[@]}" "${bams[@]}" --step forcecn \
    --prior_outdir "$out/subclones" --outdir "$out/forcecn" --rho 0.5 --psi 3.0

# The flat chr18 slice gives no sane refitcn preset, so refit from a copy
# whose second segment is made to look like a 2+1 gain.
mkdir refit_prior
cp -RL subclones/tmpBattenberg refit_prior/
awk -F'\t' 'BEGIN { OFS = "\t" } $1 == "2" { $5 = 0.62; $7 = 0.15 } 1' \
    subclones/tmpBattenberg/"$t"_subclones.txt > refit_prior/tmpBattenberg/"$t"_subclones.txt
nextflow -q run "$repo/main.nf" "${common[@]}" "${bams[@]}" --step refitcn \
    --prior_outdir "$out/refit_prior" --outdir "$out/refitcn" \
    --chromosome 18 --start_position 18559675 --major_allele 2 --minor_allele 1

# Finalise the original solution while tmpBattenberg/ holds the forcecn attempt.
nextflow -q run "$repo/main.nf" "${common[@]}" "${bams[@]}" --step finalise \
    --prior_outdir "$out/forcecn" --outdir "$out/finalise" --subclones_dir "$out/subclones/subclones_original"

"$py" - "$out" "$t" <<'EOF'
import sys
import tarfile
from pathlib import Path

import pandas as pd

out, t = Path(sys.argv[1]), sys.argv[2]
orig = out / "subclones/subclones_original"
force = out / "forcecn/subclones_rho0.5000_psi3.0000"
refit = out / "refitcn/subclones_chr18_pos18559675_maj2_min1"


def rho_psi(d: Path) -> pd.Series:
    return pd.read_csv(d / f"{t}_rho_and_psi.txt", sep="\t", index_col=0).loc["FRAC_GENOME"]


def purity_ploidy(d: Path) -> pd.Series:
    return pd.read_csv(d / f"{t}_purity_ploidy.txt", sep="\t").iloc[0]


# The rebuilt table: 68 fields, empty first header cell, 1-based index.
for d in (orig, force, refit, out / "finalise"):
    lines = (d / f"{t}_subclones.txt").read_text().splitlines()
    assert all(len(line.split("\t")) == 68 for line in lines), d
    assert lines[0].split("\t")[:2] == ["", "chr"] and lines[1].startswith("1\t"), d

# A refit lands within the 3.0.0 search window (+-5 % of the rho range) of
# its preset, and ploidy is recomputed from the new profile.
assert abs(rho_psi(force)["rho"] - 0.5) <= 0.05, rho_psi(force)
assert abs(rho_psi(refit)["rho"] - 0.6316) <= 0.05, rho_psi(refit)
assert purity_ploidy(force)["purity"] == rho_psi(force)["rho"]
assert purity_ploidy(force)["psi"] != purity_ploidy(orig)["psi"]

# Finalise publishes the accepted solution, not the latest attempt.
fin = out / "finalise"
for name in ("_rho_and_psi.txt", "_purity_ploidy.txt", "_subclones.txt"):
    assert (fin / f"{t}{name}").read_bytes() == (orig / f"{t}{name}").read_bytes(), name
    assert (fin / f"tmpBattenberg/{t}{name}").read_bytes() == (orig / f"{t}{name}").read_bytes(), name
assert (fin / f"{t}{name}").read_bytes() != (out / f"forcecn/tmpBattenberg/{t}{name}").read_bytes()

# Caveman inputs: one row per segment with a copy number, 1 - rho contamination.
table = pd.read_csv(orig / f"{t}_subclones.txt", sep="\t").dropna(subset=["nMaj1_A", "nMin1_A"])
tumour = pd.read_csv(fin / f"{t}_caveman_tumour_cn_input.txt", sep="\t", header=None)
assert tumour[3].tolist() == (table["nMaj1_A"] + table["nMin1_A"]).astype(int).tolist()
assert float((fin / "CAVEMAN_NCONTAMINATION.txt").read_text()) == round(1 - rho_psi(orig)["rho"], 5)
members = tarfile.open(fin / "intermediates.tar.gz").getnames()
assert f"./{t}_mutantLogR_gcCorrected.tab" in members, members
assert not any("alleleFrequencies" in p.name for p in (fin / "tmpBattenberg").iterdir())

for name, d in (("original", orig), ("forcecn 0.5/3.0", force), ("refitcn 18:18559675 2+1", refit)):
    print(f"{name}: rho {rho_psi(d)['rho']:.4f} psi {rho_psi(d)['psi']:.4f} ploidy {purity_ploidy(d)['ploidy']:.4f}")
print("mock checks passed.")
EOF
