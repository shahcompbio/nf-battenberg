# The tests/mini dataset

A tiny synthetic dataset for a real (non-stub) `nf-battenberg` run. It is
small enough to run off a laptop-built container yet complete enough to
exercise every `subclones` process: allele counting, BAF/LogR, impute2
phasing, segmentation, and the fit. The whole tree is about 7 MB. The two
`.sam` sources are most of it and compress well.

## What it is

- 23 chromosomes, 30 kb each, seeded-random sequence. `generate.py` names the
  panel files `_chr1`..`_chr23` after the pipeline scatter index. Their
  *contents* name the chromosomes `1`..`22` and then `X`. The `ascat.loadData`
  function matches rows against `c(1:22, "X")`, so a numeric `chr23` gives it
  an empty table and `split_genome` never returns. `chrom_label` in
  `generate.py` handles this.
- 30 SNPs per chromosome, spaced 1000 bp apart from position 500. Every
  other SNP is heterozygous in the normal sample.
- A tumour/normal pair, 20 reads per SNP, 100 bp, single-end. The tumour
  has a copy-number gain on chr2 (+30% depth, BAF ~0.33/0.67) and a loss
  on chr5 (-40% depth, BAF ~0.2/0.8). Both propagate to differential
  copy-number calls in `tumour_subclones.txt`.
- The five Battenberg reference panels, matched to the SNP set.

## Layout

| Path | Format |
|------|--------|
| `reference.fa` (`.fai` after build) | FASTA, 60-col, 23 records |
| `tumour.bam`, `normal.bam` (+ `.bai`) | coordinate-sorted, `SM:tumour` / `SM:normal` |
| `tumour.sam`, `normal.sam` | the plain-text sources for the BAMs |
| `1000genomesloci/1000genomesloci2012_chr{1..23}.txt` | `<chrom>\t<pos>`, no header; chrom is `1`..`22`/`X` |
| `1000genomesloci/1000genomesAlleles2012_chr{1..23}.txt` | `position\ta0\ta1`, header, a0/a1 in 1..4 |
| `impute/impute_info.txt` | 7 columns, tab, no header |
| `impute/chr{1..23}.legend` | `id position a0 a1`, space, header |
| `impute/chr{1..23}.hap` | 0/1 matrix, space, no header |
| `impute/chr{1..23}.map` | `position COMBINED_rate(cM/Mb) Genetic_Map(cM)`, space, header |
| `probloci.txt.gz` | gzipped `Chr\tPos`, header |
| `ignored-contigs.txt` | empty |

## Regenerating

```bash
python3 tests/mini/generate.py && bash tests/mini/build.sh
```

`generate.py` is stdlib-only with a fixed seed. `build.sh` runs `samtools`
(0.1.20) inside the image (default tag `nf-battenberg:prod`, override with
`bash tests/mini/build.sh <tag>`) to write `reference.fa.fai` and to sort and
index the BAMs. The repository already holds the generated files, so a run
needs neither step.

## Running

The `mini` profile in `nextflow.config` wires every path, sets
`process.container = 'nf-battenberg:prod'`, and runs Docker under
`--platform=linux/amd64` (so it works on an Apple-silicon laptop):

```bash
nextflow run . -profile mini --step subclones
```

For `finalise` / `refitcn` / `forcecn`, point `--prior_outdir` at a completed
`subclones` output tree (which carries `tmpBattenberg/` and the solution dir):

```bash
nextflow run . -profile mini --step forcecn \
    --prior_outdir tests/mini/out --rho 0.5 --psi 3.0 --outdir tests/mini/out_forcecn
```

The `impute_info.txt` PAR flag is 1 on every row, so `--sex MALE` also keeps
all 23 chromosomes.

## Validated reach

Run in `nf-battenberg:prod` under amd64 emulation; the whole `subclones` step
finishes in ~90 s.

| Step | Reach |
|------|-------|
| `subclones` | **full, real**. `battenberg.pl` runs through every stage (allelecount, baflog, impute2 phasing, combine, segment, fitcn, subclones), with real ASCAT R, real `impute2`, and the real subclones caller. chr2 shows a CN gain (ntot ~7.6, 5+3) and chr5 a loss (ntot ~0.4) in `tumour_subclones.txt`. |
| `forcecn` | **full, real**. Re-runs `battenberg.pl -p subclones` with a forced rho and psi. chr2 refits to 3+2. |
| `refitcn` | **full, real**. Recomputes rho and psi through `assets/ascat.R` and `FitCopyNumber.R`, then re-runs subclones. chr2 refits to 2+1. |
| `finalise` | Reaches the real `battenberg.pl -p finalise`. It then fails inside `battenberg_CN_to_VCF.pl` (`VCFCNConverter.pm`: uninitialised `$start_allele`) on the degenerate synthetic CN calls. To go further, feed it a tumour with realistic allelic imbalance. |

The Nim counters (`assets/label_position_by_index`, `assets/allele_count`)
produce the expected per-SNP counts. `generate.py --self-check` passes.
`build.sh` builds and indexes both BAMs.

An `nf-test` wrapper for the `subclones` run lives at
`tests/integration/mini.nf.test` with its own `nf-test.config`. The default
`nf-test test` does not see that directory, so `nf-test test` skips it. Run it
with the image built:

```bash
nf-test test --config tests/integration/nf-test.config
```
