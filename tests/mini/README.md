# tests/mini

A tiny synthetic dataset for a real (non-stub) `nf-battenberg` run. It is
small enough to run off a laptop-built container yet complete enough to
exercise every `subclones` process: allele counting, BAF/LogR, impute2
phasing, segmentation, and the fit. The whole tree is about 7 MB; the two
`.sam` sources are most of it and compress well.

## What it is

- 23 chromosomes `chr1`..`chr23` (`chr23` stands in for X), 30 kb each,
  seeded-random sequence.
- 30 SNPs per chromosome at fixed positions (500, 1500, ... 29500). Every
  other SNP is heterozygous in the normal sample.
- A tumour/normal pair, 20 reads per SNP, 100 bp, single-end. The tumour
  has a copy-number gain on `chr2` (+30% depth, BAF ~0.33/0.67) and a loss
  on `chr5` (-40% depth, BAF ~0.2/0.8).
- The five Battenberg reference panels, matched to the SNP set.

## Layout

| Path | Format |
|------|--------|
| `reference.fa` (`.fai` after build) | FASTA, 60-col, 23 records |
| `tumour.bam`, `normal.bam` (+ `.bai`) | coordinate-sorted, `SM:tumour` / `SM:normal` |
| `tumour.sam`, `normal.sam` | the plain-text sources for the BAMs |
| `1000genomesloci/1000genomesloci2012_chr{1..23}.txt` | `<chrom>\t<pos>`, no header |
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
index the BAMs. The generated files are committed, so a run needs neither
step.

## Running

```bash
nextflow run . -profile docker --step subclones \
    --tumor_bam tests/mini/tumour.bam --normal_bam tests/mini/normal.bam \
    --reference tests/mini/reference.fa --sex FEMALE \
    --impute_info tests/mini/impute/impute_info.txt \
    --impute_dir tests/mini/impute/ \
    --thousand_genomes_loc tests/mini/1000genomesloci/ \
    --prob_loci tests/mini/probloci.txt.gz \
    --ignore_contigs_file tests/mini/ignored-contigs.txt \
    --outdir tests/mini/out/
```

The `impute_info.txt` PAR flag is 1 on every row, so `--sex MALE` also keeps
all 23 chromosomes.

## Validated reach

- `assets/label_position_by_index` and `assets/allele_count` (the Nim
  counters) run against `tumour.bam` / `normal.bam` in the image and produce
  the expected per-SNP counts, including the `chr2` gain and `chr5` loss.
- `python3 tests/mini/generate.py --self-check` passes.
- `bash tests/mini/build.sh` builds and indexes both BAMs.
- Full `subclones` pipeline: TODO — filled in by the integration run.
