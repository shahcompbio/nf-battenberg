# Battenberg 3.0.0 against cgpBattenberg 1.4.0

This document compares, stage by stage, what the cgpBattenberg 1.4.0 R scripts do with what
upstream R Battenberg 3.0.0 does, and measures how close 3.0.0 output gets to the output
contract that `nf-battenberg` and the Isabl `BATTENBERG` app have today. The comparison sections
come from reading the code, the two README files, and one real production analysis. The run
sections (the chr18 run, the genome-wide run, the baseline pair, project 575, the mock run, and the cluster trace)
report measured runs.

**Verdict.** 3.0.0 keeps the core Battenberg algorithm and the default settings production uses
today, adds GC correction, segment merging, and copy-number masking, and it keeps the
`rho_and_psi.txt` layout that the `purity`, `ploidy`, and `rho_psi` results read. It doesn't
reproduce the rest of the contract. The [breaks list](#breaks) names 11 items. Seven are hard
breaks: production lacks the mandatory GC-correction files, chromosome X changes its file names
from `chr23` to `chrX`, `subclones.txt` splits into two renamed files, the raw-data plots get new
names, the copy-number VCF disappears, the Caveman inputs lose both of their sources, and
`battenberg()` has no refit entry point. Four are content changes under unchanged names: the
subclone table, the purity and ploidy values, the plots behind three result keys, and
`intermediates.tar.gz`. All 11 can
close inside the pipeline without patching the R package, but purity, ploidy, and the subclone
calls themselves can't match today's values, because 3.0.0 GC-corrects LogR and merges segments.
The `battenberg_3.0.0` branches close or ship all 11 breaks, as [Implementation](#implementation)
describes.

## How to read the citations

Each claim ends with its source in parentheses. Paths use these prefixes:

| Prefix | Path |
|---|---|
| `cgp:` | cgpBattenberg 1.4.0 `perl/` tree (R scripts in `cgp:share/battenberg/`) |
| `bb:` | `repos/battenberg` (R Battenberg 3.0.0) |
| `nf:` | `repos/nf-battenberg` at `main` (0afe885, the 1.5.0 pipeline this comparison reads) |
| `app:` | `repos/isabl_apps/isabl_apps/apps` |

"Real data" means the production analysis extracts that the research notes examined, and the
sample `data/IID_H216466_T01_01_WG01_subclones.txt` in this workspace. Statements marked
"(inferred)" come from reading code without running it.

## Allele counting, BAF, and LogR

The following table sets the allele-counting and BAF/LogR settings side by side:

| Setting | 1.4.0 | Pipeline today | 3.0.0 |
|---|---|---|---|
| Counter | The Nim counter of `toil_battenberg` v1.0.7, `toil_battenberg/data/allele_count`, the same as today. Toil counted before it called `battenberg.pl`, so the `alleleCounter` stage of cgpBattenberg (`cgp:lib/Sanger/CGP/Battenberg/Implement.pm:50,66`) didn't run (analysis 597599: `head_job.toil`, no `allelecount` log) | Its own Nim counter, `assets/allele_count` (`nf:modules/local/allele_count.nf:39`) | `alleleCounter` (`bb:R/battenberg.R:81`) |
| Min base quality | 20, Nim default, as today | 20, Nim default (`nf:assets/allele_count.nim:15`) | 20 (`bb:R/battenberg.R:97`) |
| Min mapping quality | 35, Nim default, as today | 35, Nim default (`allele_count.nim:14`) | 35 (`bb:R/battenberg.R:98`) |
| Reference FASTA | Not used: the Nim command has no reference (`head_job.toil`) | Not used | Not passed (`bb:R/prepare_wgs.R:13-24`) |
| Unit of work | 870 Toil jobs: each sample and chromosome split into about 19 pieces, at most 5 min each (analysis 597599: `stats_toil.subclones.txt`) | 46 tasks: chromosomes 1..23 for tumor and normal (`nf:subworkflows/local/subclones.nf:23-33`) | One `foreach` over chromosome names (`bb:R/prepare_wgs.R:404-423`) |
| Loci filename | `1000genomesloci2012_chr<index>.txt`, index 1..23 (`Implement.pm:63`) | `1000genomesloci2012_chr${chrom}.txt`, 1..23 (`allele_count.nf:25`) | `g1000prefix` + chromosome name + `.txt`, so `chrX` (`bb:R/prepare_wgs.R:409`) |
| Counts filename | `<sample>_alleleFrequencies_chr<index>.txt` | `<SM>_alleleFrequencies_chr<1..23>.txt` (`allele_count.nf:21,42`) | `<sample>_alleleFrequencies_chr<name>.txt` (`bb:R/prepare_wgs.R:408,416`) |
| Normal depth filter | 10, hard-coded in the `RUN_BAF_LOG` template (`Implement.pm:51`) | Same as 1.4.0 | `min_normal_depth` 10 (`bb:R/battenberg.R:96`) |
| A/B allele choice | `runif` with no seed (`cgp:share/battenberg/GetBAFLogR.R:93`) | Same as 1.4.0 | `set.seed(Sys.time())`; `prepare_wgs` passes no seed (`bb:R/prepare_wgs.R:48,50,112`) |
| LogR formula | `log2(ratio / mean(ratio))` (`GetBAFLogR.R:101-113`) | Same as 1.4.0 | Identical (`bb:R/prepare_wgs.R:118-126`) |
| GC correction | None (`Implement.pm:51`) | None | Mandatory for WGS (`bb:R/battenberg.R:171-173`) |

### Changes in algorithm and settings

- **GC correction is new and mandatory.** `battenberg()` stops when `gccorrectprefix` is `NULL`
  (`bb:R/battenberg.R:171-173`), `prepare_wgs()` always calls `gc.correct.wgs`
  (`bb:R/prepare_wgs.R:439-444`), and that function stops on a `NULL` prefix
  (`bb:R/prepare_wgs.R:265-267`). It drops every SNP with no exact position match in the GC
  files, picks the best-correlated short and long GC windows, fits a spline model, and replaces
  LogR with the residuals (`bb:R/prepare_wgs.R:263-371`). Replication-timing correction is
  optional (`bb:R/battenberg.R:76`). Fit, subclone calling, and the male chromosome X caller read
  the corrected file `<t>_mutantLogR_gcCorrected.tab` (`bb:R/battenberg.R:539`).
- **Chromosome X takes its name from `impute_info.txt`.** 3.0.0 builds every per-chromosome file
  name from column 1 of `impute_info.txt` (`bb:R/prepare_wgs.R:409`). If that column says `X`,
  3.0.0 looks for `..._chrX.txt`, while production loci, allele, and counts files use `chr23`. A
  missing `<t>_alleleFrequencies_chr<name>.txt` file doesn't raise an error: `run_haplotyping`
  falls through to the SNP6 code path (`bb:R/impute.R:337,347`).
- **The `.tab` files lose their row-name column.** 1.4.0 writes `snp1..snpN` row names, so data
  rows have four fields under a three-field header (`GetBAFLogR.R:104-120`). 3.0.0 writes
  `row.names=F` (`bb:R/prepare_wgs.R:130-133`).
- **Males keep chromosome X at this stage in both versions.** 3.0.0 keeps only `impute_info` rows
  with `is_par == 1` for a male (`bb:R/impute.R:68`), and the 1.4.0 reference generator flags both
  pseudoautosomal rows as `1` (`cgp:bin/download_generate_bberg_ref_files.pl:73-91`), so `X` stays
  in the chromosome list.

### New outputs in 3.0.0

The following files are new: `<t>_alleleCounts.tab` (`bb:R/prepare_wgs.R:127,134`),
`<t>_mutantLogR_gcCorrected.tab`, and `<t>_GCwindowCorrelations_{before,after}Correction.txt`
(`bb:R/prepare_wgs.R:263-371`).

### Pipeline additions at this stage

- **The pipeline counts with `alleleCounter`, as 3.0.0 does.** `ALLELE_COUNT` runs the
  `getAlleleCounts` command, `alleleCounter -m 20 -q 35 --dense-snps` (`bb:R/prepare_wgs.R:12-28`),
  one task per sample and chromosome, then passes `skip_allele_counting=TRUE`. It names the X file
  `chrX`. The pipeline no longer has the Nim counter that 1.4.0, 1.4.1 and 1.5.0 used, inherited
  from `toil_battenberg`. It
  queried the BAM index once per SNP, so it decompressed the same BAM blocks again for every SNP
  they hold. Toil hid the cost by splitting each chromosome into about 19 parallel jobs; the
  pipeline ran one task per chromosome. On analysis 605639 it took 74 of 88 CPU hours and 4.1 h
  for tumour chr2. `alleleCounter` counted tumour chr21 in 1 min, against 39 min for the Nim
  counter.
- **`BAFLOG` seeding goes away.** Today `BAFLOG` copies the counts into `tmpBattenberg/` and
  touches 46 progress markers so that `battenberg.pl` skips its own counting
  (`nf:modules/local/baflog.nf:34-39`). 3.0.0 needs only `skip_allele_counting=TRUE`.
- **`assets/ascat.R` can't read the 3.0.0 `.tab` layout (inferred).** It reads `mutantLogR.tab`
  and `mutantBAF.tab` with `row.names=1` (`nf:assets/ascat.R:119,122`). With no row-name column,
  `Chromosome` becomes the row names, and its duplicate values make `read.table` stop.

### Inferred

- The Nim counter's counts differ from `alleleCounter`'s. On tumour chr21 of IID_H216466 (measured
  on 2026-11-03), all 494,784 positions are present in both, 65 % have identical counts, and mean
  depth is 0.4 % lower with `alleleCounter` (126.90 against 127.41). `alleleCounter` keeps only
  proper pairs (`-f 3`) and drops duplicates, QC failures, and secondary and supplementary reads
  (`-F 3852`); the Nim counter applied none of these filters, which most likely explains the gap.
- To keep today's LogR, a pipeline can skip `battenberg()` and `prepare_wgs()`, call
  `getBAFsAndLogRs()` directly, and copy `<t>_mutantLogR.tab` to
  `<t>_mutantLogR_gcCorrected.tab`. Both files have three columns, a header, and no row names. A
  dummy GC prefix doesn't work, because `gc.correct.wgs` reads the files.

## Phasing

The following table compares the phasing engines:

| Setting | 1.4.0 `impute2` | 3.0.0 `impute2` (the `battenberg()` default) | 3.0.0 Beagle5 (`battenberg_wgs.R`) |
|---|---|---|---|
| Selected by | Always | `usebeagle=FALSE` (`bb:R/battenberg.R:106`) | `USEBEAGLE=TRUE` (`bb:inst/example/battenberg_wgs.R:136`) |
| Chunks | 5 Mb from each `impute_info` row, run in series (`cgp:share/battenberg/RunImpute.R:38-48`) | 5 Mb, run in series (`bb:R/impute.R:20-44`) | Whole chromosome in one call (`bb:R/impute.R:359-387`) |
| Chunk start | `-int b e` (`RunImpute.R:45`) | `-int b+1 e`, so a boundary SNP lands in one chunk only (`bb:R/impute.R:26-35`) | — |
| Extra flags | `-Ne 20000 -phase` | `-Ne 20000 -phase -seed  -os 2`: `-seed` has no value (`bb:R/impute.R:36-40`) | `window` 40 cM, `overlap` 4 cM, max heap 15 GB in the example, 10 GB by default (`bb:R/battenberg.R:110-113`; `battenberg_wgs.R:137-140`) |
| Exit code | Ignored | Checked with `stopifnot` (`bb:R/impute.R:41-42`) | — |
| Heterozygous-SNP filter | 0.1 < normal BAF < 0.9 (`GenerateImputeInputFromAlleleFrequencies.R:32,103-118`) | 0.1, the `generate.impute.input.wgs` default (`bb:R/prepare_wgs.R:171,225-232`) | Same input as `impute2` |
| Normal depth 0 | Genotype `0 0 0` | Genotype `1 0 0`, homozygous reference (`bb:R/prepare_wgs.R:221`) | Same input as `impute2` |
| Reference files | Legend, map, hap | Legend, map, hap; existence checked at start (`bb:R/impute.R:88-90`) | Legend only from `impute_info`, plus a `bref3` panel, PLINK maps, the Beagle jar, and Java (`bb:R/impute.R:82-86`) |

### Changes in algorithm and settings

- **`impute2` gets an empty `-seed`.** The `seed` argument of `run.impute` never reaches the
  command line (`bb:R/impute.R:14,39`). How `impute2` parses `-seed  -os 2` is an
  [open question](#open-questions).
- **`javajre` never reaches Beagle.** `battenberg()` accepts it (`bb:R/battenberg.R:114`) but
  doesn't pass it to `run_haplotyping` (`bb:R/battenberg.R:377-397`), so Beagle runs the `java`
  on `PATH`.
- **The haplotyped-BAF algorithm is the same.** Compare `GetHaplotypedBAFs.R:35-70` with
  `bb:R/haplotype.R:61-103`. Both apply `minCounts` 10 to tumor counts. The per-chromosome files
  lose their `snpN` row names (`bb:R/haplotype.R:104`).
- **The genome-wide file changes its name.** 1.4.0 writes
  `<t>_allChromosomes_heterozygousMutBAFs_haplotyped.txt` (`Implement.pm:57`). 3.0.0 writes
  `<t>_heterozygousMutBAFs_haplotyped.txt` without row names (`bb:R/battenberg.R:405-408`).
- **3.0.0 deletes its `impute2` chunk files** (`bb:R/impute.R:406`). 1.4.0 never does, because
  its cleanup glob doesn't match the chunk names (`Implement.pm:114-115`).

### New steps in 3.0.0

- `write_battenberg_phasing` defaults to `TRUE` and writes `<t>_Battenberg_phased_chr<name>.vcf`
  after segmentation (`bb:R/battenberg.R:115,422-431`).
- External haplotypes (`externalhaplotypefile`) and multi-sample phasing exist, and production uses
  neither (`bb:R/impute.R:326-334,421-444`).
- The 1.4.0 file `<t>_impute_input_chrsample_g.txt` has no 3.0.0 counterpart
  (`GenerateImputeInputFromAlleleFrequencies.R:123-132`; `bb:R/prepare_wgs.R:239`).

### Pipeline additions at this stage

Today `IMPUTE` runs the six phasing stages as a 23-way scatter (`nf:nextflow.config:38`;
`nf:subworkflows/local/subclones.nf:57-70`). 3.0.0 exports `run_haplotyping()` and
`combine.baf.files()`, so a per-chromosome task can call `run_haplotyping(chrom=<name>, ...)` and
a gather task can call `combine.baf.files()`. Then `battenberg(skip_phasing=TRUE)` picks up from
those files (`bb:R/battenberg.R:318`). Each task's working directory needs both
`_alleleFrequencies_chr<name>.txt` files, the problem-loci file, and an `impute_info.txt` whose
paths resolve from that directory: 3.0.0 reads the paths as written, relative to R's working
directory (`bb:R/impute.R:64-66,88-90`).

No phasing file appears in the output contract or in `APPLICATION_RESULTS`
(`nf:README.md:148-166`; `app:battenberg/constants.py:11-90`). They reach `--outdir` only inside
`tmpBattenberg/`.

### Inferred

- `-os 2` likely leaves the `_haps` files unchanged, and `b+1` removes duplicate boundary rows.
- Beagle5 and `impute2` phase differently, so segmentation input differs even with identical
  counts. The `-XX:+UseParallelOldGC` flag (`bb:R/impute.R:256-282`) may stop a modern JVM from
  starting, because recent Java releases removed that option.

### History: the 1.5.0 check against Toil

In September 2026, one real WGS pair ran through the 1.5.0 pipeline and through `toil_battenberg`
in production. The following table compares the two runs stage by stage:

| Stage | Result |
|---|---|
| Tumour and normal `*_alleleFrequencies_chr11.txt` | Byte-identical |
| Per-segment LogR | Bit-identical, all 25 segments |
| The 1,525,510 haplotyped BAFs | Same SNPs. 45.7 % differ by an exact mirror, such as 0.517 against 0.483 |
| Copy-number calls | 25 of 25 segments agree on boundaries, major and minor copy number, and clonal fraction |
| The ploidy | 2.96798 against 2.96919 |
| The purity | 0.6037 against 0.6349 |

The purity gap is phase noise, not a defect. `impute2` picks the phase of each block without a
fixed seed, so the mirrored BAFs shift each segment's BAF mean slightly. The sample has one
allelically imbalanced segment, at `chr11:134348134`, and ASCAT reads purity from it alone:
`rho = (2 * BAF - 1) / (1 - BAF)` turns its BAF gap of 0.00454 into exactly the reported purity
gap of 0.03115. Production doesn't reproduce its own purity either. When you compare two
Battenberg runs, compare the copy-number calls and the ploidy. The 3.0.0 pipeline doesn't have
this problem across reruns, because its `impute2` call runs with seed 0 (see
[Open questions](#open-questions)).

## Segmentation and fit

`nf-battenberg` passes no segmentation or fit flags to `battenberg.pl`, so its defaults apply
(`nf:modules/local/battenberg_core.nf:34`). The following table maps each one to 3.0.0:

| `battenberg.pl` option, default | Reaches | 3.0.0 `battenberg()` argument, default |
|---|---|---|
| `-sg` 10 | Segmentation gamma 10, `kmin` 3 | `segmentation_gamma` 10, `segmentation_kmin` 3; the example sets gamma 20 (`battenberg_wgs.R:120`) |
| `-pg` 1 | Phasing gamma 1, phasing `kmin` 1 | `phasing_gamma` 1, `phasing_kmin` 1 |
| `-cd` 0 | `dist_choice` | `clonality_dist_metric` 0 |
| `-ad` 1 | `ascat_dist_choice` | `ascat_dist_metric` 1 |
| `-bt` 0.51 | `uninformative_BAF_threshold` | `uninformative_BAF_threshold` 0.51 |
| `-lg` 1 | `gamma_param` | `platform_gamma` 1 |
| `-mp` 1.6, `-xp` 4.8 | Only the ploidy filter | `min_ploidy` 1.6, `max_ploidy` 4.8; now also bound the grid and the refit window |
| `-mr` 0.1 | The rho filter | `min_rho` 0.1, plus new `max_rho` 1.0; the example sets 1.02 (`battenberg_wgs.R:128`) |
| `-mg` 0.63 | No effect (see the pre-existing issues) | `min_goodness` 0.63, also no effect |
| — | — | New: `calc_seg_baf_option` 3, `prior_breakpoints_file` `NULL`, `enhanced_grid_search` off (on in the example, `battenberg_wgs.R:23`) |

Sources: `cgp:bin/battenberg.pl:49-59`; `Implement.pm:57-59`; `bb:R/battenberg.R:83-128`. The
segmentation script computes `kmin = min(3, gamma)`, which gives 3 and 1 for gammas 10 and 1
(`cgp:share/battenberg/segmentBAFphased.R:28-49`).

### Changes in segmentation

- **Splitting before segmentation.** 3.0.0 first splits each chromosome at SNP gaps of 3 Mb or more and at prior
  breakpoints, and segments each piece with its own standard deviation
  (`bb:R/segmentation.R:203-259,360-366`). 1.4.0 segments each whole chromosome in one pass
  (`segmentBAFphased.R:55-109`).
- **Segment BAF.** With `calc_seg_baf_option=3`, 3.0.0 takes the segment median unless it's 0 or
  1, then the mean (`bb:R/segmentation.R:316-334`). 1.4.0 always takes the PCF mean.
- **Unchanged:** the two-pass PCF with phasing-switch flipping and the `BAFphased` rule
  (`segmentBAFphased.R:88`; `bb:R/segmentation.R:300`).
- **Output layout.** `<t>.BAFsegmented.txt` keeps its name but drops the `snpN` column: five
  fields instead of six (`segmentBAFphased.R:111`; `bb:R/segmentation.R:398-399`).
  `<t>.logRsegmented.txt` drops it too: three columns instead of four
  (`bb:R/fitcopynumber.R:141`).
- **Plots.** `<t>_chr<c>.png` becomes `<t>_segment_chr<c>.png`; `<t>_RAFseg_chr<c>.png` keeps its
  name (`bb:R/segmentation.R:368,380`).

### Changes in the fit

- **Input LogR** is the GC-corrected file (`bb:R/battenberg.R:539,553`).
- **First grid.** 1.4.0 searches psi 1.0 to 5.4 and rho 0.10 to 1.05
  (`cgp:share/battenberg/ascat.R:1062-1063`). 3.0.0 derives the bounds from the settings: psi from
  `min_ploidy - 0.6` to `max_ploidy + 0.6`, rho from `max(min_rho - 0.03, 0.05)` to
  `max_rho + 0.03` (`bb:R/clonal_ascat.R:1293-1299`). With defaults, psi is the same and rho runs
  0.07 to 1.03.
- **Second, clonal search** starts from `min_ploidy..max_ploidy` and `min_rho..max_rho`
  (`bb:R/fitcopynumber.R:176`) instead of fixed bounds (`ascat.R:1701-1708`).
- **`FRAC_GENOME` psi** is no longer the grid value: `recalc_psi_t` replaces it with a
  length-weighted psi over the clonal segments (`bb:R/clonal_ascat.R:1641-1652`). The grid still
  supplies rho and ploidy.
- **100% purity fallback** uses the configured ploidy and rho bounds instead of hard-coded ones
  (`ascat.R:1525`; `bb:R/clonal_ascat.R:1391`).
- **Solution status.** Every grid search now writes `<t>_copynumber_solution_status.txt`, and a
  search with no solution returns `NA` instead of leftover values
  (`bb:R/clonal_ascat.R:1405-1430`).
- **The fit no longer writes `<t>_cellularity_ploidy.txt`.** `callSubclones` writes
  `<t>_purity_ploidy.txt` instead, with columns `purity ploidy psi`, and its ploidy comes from the
  final profile, weighted by subclone fractions, rather than the grid (`bb:R/fitcopynumber.R:372-391`).
- **Plots.** `_distance.png`, `_copynumberprofile.png`, and `_nonroundedprofile.png` keep their
  names but now come from the ASCAT package, with one panel instead of two for the profile
  (`bb:R/clonal_ascat.R:1433-1476`; `cgp:share/battenberg/ascat.R:1420-1436,1559-1621`).

### The purity and ploidy file

Both versions write `<t>_rho_and_psi.txt` with the same `write.table` call
(`cgp:share/battenberg/FitCopyNumber.R:138-139`; `bb:R/fitcopynumber.R:183-184`), and real files
confirm this layout:

```text
rho	psi	ploidy	distance	is.best
ASCAT	<rho>	<psi>	<ploidy>	NA	NA
FRAC_GENOME	<rho>	<psi_t>	<ploidy>	<dist>	<!is.ref.better>
REF_SEG	<rho>	<psi>	<ploidy>	<dist>	<is.ref.better>
```

Both versions' subclone callers read the `FRAC_GENOME` row whatever `is.best` says
(`cgp:share/battenberg/callSubclones.R:40-41`; `bb:R/fitcopynumber.R:933-940`). The app reads the
same row, `purity = value[1]` and `ploidy = value[3]` (`app:battenberg/apps.py:286-288`). The
layout holds under 3.0.0; the values change.

### Inferred

- `read_bafsegmented` reads five columns (`bb:R/util.R:77-80`), so a 1.4.0 `BAFsegmented.txt`
  with its extra ID column doesn't parse. A resume from a 1.4.0 `tmpBattenberg/` into 3.0.0 fails.

## The subclone caller, refit, force, and finalise

The following table compares the subclone caller:

| Aspect | 1.4.0 `callSubclones.R` | 3.0.0 `callSubclones()` |
|---|---|---|
| `rho` and `psi` source | `FRAC_GENOME` row (`callSubclones.R:35-41`) | Same row, plus `distance` (`bb:R/fitcopynumber.R:933-941`) |
| LogR | `<t>_mutantLogR.tab` (`callSubclones.R:76`) | `<t>_mutantLogR_gcCorrected.tab` (`bb:R/battenberg.R:539,575`) |
| Significance, distance, permutations | 0.05, 0.01, 1000, hard-coded (`callSubclones.R:59-61`) | Same values as arguments (`bb:R/battenberg.R:585-589`) |
| Test for a second state | t-test against the nearest corner; up to six solutions A to F (`callSubclones.R:158-232`) | Identical logic (`bb:R/fitcopynumber.R:476-552`) |
| Bootstrap seed | `Sys.time()` before each bootstrap (`callSubclones.R:212`) | One `set.seed`, defaulting to `Sys.time()` (`bb:R/fitcopynumber.R:216,218`) |
| Segment merging | None | New: adjacent segments up to 3 Mb apart merge when their states match or their BAF and LogR don't differ significantly, then the caller runs again (`bb:R/fitcopynumber.R:266-273,760`) |
| High copy-number masking | None | New: states larger than `max_allowed_state` 250 become `NA` (`bb:R/fitcopynumber.R:276-283`; `bb:R/battenberg.R:99`) |
| Male chromosome X | No dedicated caller | `callChrXsubclones` runs a LogR-only PCF (gamma 1000, `kmin` 100) and rewrites the X rows (`bb:R/battenberg.R:594-604`) |

Neither version is reproducible run to run: the A/B allele choice and the bootstrap both seed
from the clock.

### The subclone table

1.4.0 writes `<t>_subclones.txt` with `row.names=T, col.names=NA`: an unnamed index column, then
67 named columns, 68 fields in all (`callSubclones.R:240-249`). The real file in `data/` has 68
fields and an empty first header cell. 3.0.0 writes three files, none with an index column
(`bb:R/fitcopynumber.R:266,287,290`):

| 3.0.0 file | Columns |
|---|---|
| `<t>_copynumber.txt` | 9: `chr startpos endpos nMaj1_A nMin1_A frac1_A nMaj2_A nMin2_A frac2_A` |
| `<t>_copynumber_extended.txt` | The 67 named columns of 1.4.0, same order |
| `<t>_copynumber_1.txt` | 67, before segment merging |

The 3.0.0 README describes `_copynumber.txt` as the full table (`bb:README.md:72-107`), but the
code writes the nine-column subset. `callChrXsubclones` hard-codes the names
`_copynumber.txt`, `_copynumber_extended.txt`, and `_purity_ploidy.txt`
(`bb:R/fitcopynumber.R:1066,1072,1321,1332`), so renaming `output.file` back to `_subclones.txt` breaks the
male X step. The pipeline has to build `_subclones.txt` after `battenberg()` finishes.

### Refit and force

Today `refitcn` computes rho and psi from a named segment with `rho_psi.py compute`, then calls the
vendored `FitCopyNumber.R` with a preset rho and psi
(`nf:modules/local/refit_cn.nf:39-40`). `forcecn` only rewrites the rho and psi fields of the
`FRAC_GENOME` row (`refit_cn.nf:41`). Both then rerun `battenberg.pl -p subclones`
(`refit_cn.nf:50-51`). `battenberg.pl` itself has no preset option; the preset exists only as
arguments 12 and 13 of `FitCopyNumber.R` (`FitCopyNumber.R:42-46,118-119`).

Under 3.0.0:

- **`battenberg()` can't refit.** It hard-codes `use_preset_rho_psi=F`
  (`bb:R/battenberg.R:563-565`).
- **The exported functions can.** `fit.copy.number(use_preset_rho_psi=T, preset_rho, preset_psi)`
  supports the preset with the same meaning as 1.4.0 (`bb:R/fitcopynumber.R:156-157`). The
  pipeline then calls `callSubclones()` with an explicit `masking_output_file`, which has no
  default (`bb:R/fitcopynumber.R:216`), and `callChrXsubclones()` for a male.
- **The force approach still works.** `load.rho.psi.file` reads `FRAC_GENOME` rho, psi, and
  distance, so editing that row and rerunning `callSubclones()` behaves as today
  (`bb:R/fitcopynumber.R:933-941`).
- **The refit formula already exists.** `calc_rho_psi_refit` gives the same rho, psi, and `psi_t`
  as `rho_psi.py compute` (`bb:R/util.R:245-250`); `suggest_refit` wraps it for one segment
  (`bb:R/util.R:265-272`).
  `cnfit_to_refit_suggestions` writes a new `<t>_refit_suggestion.txt`
  (`bb:R/battenberg.R:616-619`).
- **A refit no longer lands on the requested values (inferred).** In the one real refit, the
  `FRAC_GENOME` row equals the requested rho and psi exactly. Under 3.0.0 the search window
  around the preset narrows and clamps to `min_ploidy..max_ploidy` and `max_rho`, and
  `recalc_psi_t` replaces psi (`bb:R/fitcopynumber.R:176`; `bb:R/clonal_ascat.R:1641-1652`). A
  requested psi outside 1.6 to 4.8 is out of reach unless the run widens the ploidy bounds.

### The finalise step

`battenberg.pl -p finalise` does six things (`Implement.pm:497-696`):

1. Writes `<t>_normal_contamination.txt` as `2(1-rho) / (2(1-rho) + psi·rho)`
   (`Implement.pm:505-511,869-882`).
2. Tars allele counts (one tarball per sample), plots, and phasing files into nine tarballs and
   deletes the sources (`Implement.pm:514-627,819-845`).
3. Deletes the remaining `impute` input chunks (`Implement.pm:629-637`).
4. Writes a segmented BAF and LogR VCF (`Implement.pm:639-652,759-810`).
5. Writes the copy-number VCF with `battenberg_CN_to_VCF.pl` (`Implement.pm:654-666,716-740`).
6. Copies plots, `rho_and_psi`, contamination, `subclones.txt`, and `cellularity_ploidy.txt` to
   the output directory (`Implement.pm:668-694`).

Of what `battenberg.pl` writes there, the pipeline's `FINALISE` publishes only the CN VCF and the
`.png` files, next to its own `intermediates.tar.gz` (`nf:modules/local/finalise.nf:22-26`). It
drops the index, the segmented VCF, the contamination file, and the tarballs.

3.0.0 has none of these steps. The CN VCF writer isn't self-contained: it needs `cgpVcf`, PCAP,
`Bio::DB::Sam`, `bgzip`, and `tabix` (`cgp:bin/battenberg_CN_to_VCF.pl:37-49`). Its logic needs
only `chr`, `startpos`, `endpos`, `nMaj1_A`, `nMin1_A`, the FASTA, and the sample names. It parses
each row by position, with the index column first (`battenberg_CN_to_VCF.pl:112-113`), so it can
read a rebuilt 68-field `_subclones.txt` but not the nine-column `_copynumber.txt`. The pipeline
replaces it with `bin/cn_vcf.py`, which reads the same five columns by name and needs no FASTA.

### Caveman inputs

`CAVEMAN_INPUTS` builds three files (`nf:modules/local/caveman_inputs.nf:22-36`):

- `CAVEMAN_NCONTAMINATION.txt` as `1 - rho` from `FRAC_GENOME` (`nf:bin/caveman_cn_inputs.py:108-109`).
- Tumor copy number as `TCN + MCN` from the CN VCF, which equals `nMaj1_A + nMin1_A`, and normal
  copy number 2 (`caveman_cn_inputs.py:47-69`).
- For a male, chromosome X segments from `assets/calc_chrX_cn.R`, which sources `fastPCF.R` from
  the cgpBattenberg share directory (`caveman_inputs.nf:24`; `nf:nextflow.config:31`;
  `nf:assets/calc_chrX_cn.R:31`).

Removing cgpBattenberg removes both sources: the CN VCF and `fastPCF.R`. 3.0.0 has
`selectFastPcf` and `getMad` in `bb:R/fastPCF.R`, but doesn't export them. The columns the Caveman
files need exist in both 3.0.0 copy-number files, and `callChrXsubclones` already writes male X
rows into them.

### Pipeline additions on 3.0.0 output

The following table shows how each script the pipeline adds would sit on 3.0.0 output:

| Addition | Today | On 3.0.0 output |
|---|---|---|
| `bin/reorder_subclones.py` | Puts the larger-fraction state first for solutions A to F; keeps the empty index column (`nf:modules/local/battenberg_core.nf:67-70`) | Still needed, because 3.0.0 keeps the same edge ordering. Works on `_copynumber_extended.txt`; fails on the nine-column file, which lacks solutions B to F (inferred). |
| `bin/plot_genomewide_cn.py` | Writes `<t>_genomewide_cn.png`; the default output name requires a `_subclones.txt` input (`nf:bin/plot_genomewide_cn.py:28-39`) | Removed: the pipeline publishes `callSubclones`' `<t>_BattenbergProfile_average.png` under that name. |
| `bin/rho_psi.py` | `compute` reads `BAF` and `LogR` from `_subclones.txt`; `force` rewrites `FRAC_GENOME` | Removed: the pipeline now calls `Battenberg::suggest_refit` and has no `rho_psi.py`. |
| `assets/ascat.R` | Redraws `*Tumor*.png` with tighter LogR bounds and keeps `*_original.png` (`battenberg_core.nf:57-65`) | The loop matches nothing, because 3.0.0 names the plot `<t>.tumour.png` (`bb:README.md:113`). The script also can't read the new `.tab` layout (inferred). |
| `assets/calc_chrX_cn.R` | Male X copy number from `mutantLogR.tab` | Loses `fastPCF.R`. Its `awk '$2=="X"'` filter assumes the 1.4.0 row-name column, so on the 3.0.0 layout it selects no rows (inferred; `calc_chrX_cn.R:33`). Overlaps `callChrXsubclones`. |
| `intermediates.tar.gz` | `*BAF.tab`, `*LogR.tab`, `*BAFsegmented.txt`, `*logRsegmented.txt` (`nf:modules/local/finalise.nf:47-50`) | `_mutantLogR_gcCorrected.tab` doesn't match `*LogR.tab`, so the tarball leaves out the LogR that 3.0.0 fits on. |
| `subclones_*/` directories | `cp tmpBattenberg/*_subclones.txt` into each (`battenberg_core.nf:77`; `refit_cn.nf:66`) | Nothing matches until the pipeline rebuilds `_subclones.txt`. |

## Reference bundle

The following table lists every reference file 3.0.0 reads for a paired WGS run, against
production's GRCh37d5 bundle and the published GRCh37 bundle (`bb:README.md:28-37`). The README
lists only tarball names; the "In the GRCh37 bundle" column maps files to tarballs through the
paths in `bb:inst/example/battenberg_wgs.R:79-92`, not by opening them.

| File | 3.0.0 needs it | Production has it | In the GRCh37 bundle | Note |
|---|---|---|---|---|
| `impute_info.txt` | Mandatory (`bb:R/battenberg.R:179-184`) | Yes, `<refdir>/impute/impute_info.txt` (`nf:main.nf:43`) | Not named in the list; the example reads it from the bundle root | Same seven columns. Column 1 now names every per-chromosome file. Paths resolve from R's working directory. |
| `impute2` legend, map, hap per chromosome | Mandatory for `impute2`; legend only for Beagle (`bb:R/impute.R:82-90`) | Yes, `<refdir>/impute/` | `battenberg_impute_1000G_v3` (inferred from the name) | Panel version may differ from production's. |
| 1000 Genomes loci, `1000genomesloci2012_chr<name>.txt` | Mandatory for counting; unused with `skip_allele_counting=TRUE` | Yes, `<refdir>/1000genomesloci/` (`nf:main.nf:42`) | `battenberg_1000genomesloci2012_v3` (`battenberg_wgs.R:81`) | Production names X `chr23`; 3.0.0 wants the `impute_info` name. Same layout. |
| 1000 Genomes alleles, `1000genomesAlleles2012_chr<name>.txt` | Mandatory (`bb:R/battenberg.R:167-169`) | Yes, same folder (`cgp:share/battenberg/GetBAFLogR.R:39`) | `battenberg_1000genomesloci2012_v3` (`battenberg_wgs.R:80`) | Same `chr23` naming issue. Alleles must be numeric codes (`bb:R/prepare_wgs.R:80-84`). |
| Problem loci | Mandatory (`bb:R/battenberg.R:175-177`) | Yes, `<refdir>/probloci.txt.gz` (`nf:main.nf:40`) | `probloci_270415.txt.gz` | Same `Chr Pos` layout. The example uses a newer list without the MHC region (`battenberg_wgs.R:86`). |
| GC content, `<prefix><chrom>.txt.gz` | Mandatory (`bb:R/battenberg.R:171-173`) | No | `battenberg_wgs_gc_correction_1000g_v3` (`battenberg_wgs.R:82`) | 21 columns with 12 window columns (`bb:R/util.R:60-63`). SNPs without an exact position match drop out. |
| Replication timing | Optional (`bb:R/battenberg.R:76`) | No | `battenberg_wgs_replic_correction_1000g_v3` (`battenberg_wgs.R:83`) | Rows must line up with the GC rows (`bb:R/prepare_wgs.R:284,290`). |
| Beagle jar, `bref3` panel, PLINK maps | Only with `usebeagle=TRUE` | No | No | The GRCh38 bundle has `beagle5.zip`; the README gives no GRCh37 download (`bb:README.md:39-50`). |
| Chromosome coordinates | No: only cell-line and germline runs read it (`bb:R/battenberg.R:243-283`) | No | No; ships at the root of `bb:` | — |
| `ignored-contigs.txt` | No: 3.0.0 takes chromosomes from `impute_info` (`bb:R/battenberg.R:204`) | Yes | No | Today `battenberg.pl` uses it to count jobs. |
| Reference FASTA | No for 3.0.0 itself | Yes | No | Only the 1.4.0 CN VCF writer needs it. `cn_vcf.py` writes `REF` as `N`, so the pipeline needs no FASTA. |

## Output contract against 3.0.0

The following table sets each row of today's output contract (`nf:README.md:148-166`) and each
`APPLICATION_RESULTS` key (`app:battenberg/constants.py:11-90`; filled in
`app:battenberg/apps.py:246-313`) against 3.0.0:

| Contract row or result key | Status | Reason |
|---|---|---|
| `{tumor}_subclones.txt`; key `subclones` | renamed | 3.0.0 writes `_copynumber.txt` (9 columns) and `_copynumber_extended.txt` (67 columns, no index). Content also changes: merged segments, `NA` masking, GC-corrected LogR, and male X rows. |
| `{tumor}_rho_and_psi.txt`; key `rho_psi` | same name, different content | Layout and rows reproduced; values change with GC correction, the new rho grid, and `recalc_psi_t`. |
| Key `purity` (`FRAC_GENOME` column 1) | same name, different content | Same file, row, and column; the value comes from a different fit. |
| Key `ploidy` (`FRAC_GENOME` column 3) | same name, different content | Same column, still the grid ploidy. 3.0.0 also writes a second, profile-based ploidy to `_purity_ploidy.txt`. |
| `*Tumor*.png`; key `target_png` | renamed | 3.0.0 writes `<t>.tumour.png` (`bb:README.md:113`); the app's glob `*_Tumor*.png` misses it (`app:battenberg/apps.py:257-262`). |
| `*_original.png` | break | The `ascat.R` redraw loop makes it, and it matches nothing on 3.0.0 names. |
| `*Germline*.png`; key `normal_png` | renamed | 3.0.0 writes `<t>.germline.png`; the glob `*_Germline*.png` misses it (`app:battenberg/apps.py:263`). |
| `*distance.png`; key `distance` | same name, different content | Now `ASCAT::ascat.plotSunrise` (`bb:R/clonal_ascat.R:1433-1440`). |
| `*_subclones_chr{1..22,X}.png`; keys `subclones_chr_*` | same name, different content | LogR axis ±3 instead of ±1, lines at segments and breakpoints (`bb:R/plotting.R:47-91`). |
| Undeclared key `subclones_png` | same name, different content | Same glob as the per-chromosome keys, set only before `SUCCEEDED` (`app:battenberg/apps.py:251-253`). |
| `{tumor}_genomewide_cn.png`; keys `genomewide_cn_plot_01..05` | same name, different content | A copy of `callSubclones`' `<t>_BattenbergProfile_average.png`. |
| `subclones_original/`, `subclones_chr*/`, `subclones_rho*/` | pipeline-only | The `cp` of `*_subclones.txt` into each needs the rebuilt file. |
| `{tumor}_battenberg_cn.vcf.gz` | closed | 3.0.0 has no VCF writer. `FINALISE` writes the file and its `.tbi` with `cn_vcf.py`, in the 1.4.0 layout, with the corrected `TCN`. |
| `intermediates.tar.gz` | pipeline-only | `FINALISE` builds it; it misses the GC-corrected LogR, and its files lose the `snpN` column. |
| `CAVEMAN_NCONTAMINATION.txt` | pipeline-only | Reads only `FRAC_GENOME` rho, so it works on 3.0.0. |
| `{tumor}_caveman_{tumour,normal}_cn_input.txt`; keys `caveman_tumour_cn`, `caveman_normal_cn` | break | Built from the CN VCF and, for males, from cgpBattenberg's `fastPCF.R`; 3.0.0 provides neither. |
| `.script.sh`, `pipeline_info/execution_{report,timeline}*.html`; `NEXTFLOW_RESULTS` keys | pipeline-only | Nextflow writes them. The app registers the report and timeline as optional results (`application_results` in `app:battenberg/apps.py`). |
| `tmpBattenberg/` (resume directory) | same name, different content | Most intermediate files change name or layout; see the earlier sections. |

`main.nf` also publishes `{tumor}_mutantLogR.tab` at the top of `--outdir`
(`nf:main.nf:88`; `nf:modules/local/baflog.nf:51`). The contract doesn't list it. 3.0.0 still
writes a file by that name, without the `snpN` column, and fits on the GC-corrected file instead.

Consumers of these results: `brass` and `jabba` read `purity` and `ploidy`
(`app:brass/apps.py:56-60,85-88`; `app:jabba/apps.py:82-86,127-128`); `clonality` reads `purity`
and requires `SUCCEEDED` and a value greater than 0.05 (`app:clonality/apps.py:127,169-173`); `wgspost`
passes the whole analysis directory as `cnv_dir` (`app:wgspost/apps.py:94-97,417-420`); `caveman`
has the reads of `caveman_*` and `purity`, but someone commented out the lines that pick the
source app, so the reads never run (`app:caveman/apps.py:87-91`). `click_wgspost`, the tool that
`wgspost` runs on `cnv_dir`, reads the CN VCF for its Circos plot (inferred). No consumer reads
`CAVEMAN_NCONTAMINATION.txt`.

Which `BATTENBERG` version a consumer reads after the merge depends on how it finds the app:

- **`brass` and `jabba` stay on 1.4.0.** They look up `BATTENBERG` by the record ID in their own
  settings row (`purity_ploidy_application`), which `patch-settings` last wrote when
  `BattenbergGRCh37` was 1.4.0. Nobody patches settings, so these apps keep reading 1.4.0 results
  and never read 3.0.0 ones. A pair that only has a 3.0.0 analysis gives them no purity and no
  ploidy. Moving them to 3.0.0 takes a deliberate settings patch of those two apps.
- **`clonality` moves to 3.0.0 with the merge.** It takes the `BattenbergGRCh37` class from code
  (`app:clonality/apps.py:120,127`), so it reads the 3.0.0 record as soon as the merged code is
  installed. A pair that only has a 1.4.0 analysis gives it no purity.
- **The matched `wgspost` reads the newest `BATTENBERG` analysis.** It looks the app up with
  `app_version: "latest"`, as the FFPE variant already did (isabl_apps branch
  `battenberg-cn-vcf`), and skips `REJECTED` analyses. The newest analysis must be `SUCCEEDED`:
  `isabl_cli` picks the highest primary key and then checks the status. A pair whose newest
  `BATTENBERG` still waits for review still fails, on the "Expected status" check.

Caveman doesn't consume `BATTENBERG` results. Commit `0fb09af` (2022-04-07) commented out its
lookup, and the lookup is still commented out on `master`. Every Caveman analysis of project 575 ran
with `dummy_cn_profile.txt` and a normal contamination of 0.1. The production chain is `BWA_MEM`,
then `PINDEL` 1.5.4, then `CAVEMAN`, and `BATTENBERG` feeds none of these. The app still writes the
two Caveman copy-number files for parity; whether to keep them is open for the lead.

## Breaks

Each item affects the contract, a result key, or the reference layout that the contract fixes
(`nf:README.md:279-281`). Items 1 to 7 are hard breaks; items 8 to 11 change content under an
unchanged name.

1. **GC-correction files.** 3.0.0 stops without them and production has none. To close: add the
   GRCh37 GC tarball to `<refdir>` and pass `gccorrectprefix`, after checking that its positions
   cover production's loci; or keep today's LogR with the `getBAFsAndLogRs()` route in the
   allele-counting section (inferred to work). Closed: the bundle now holds the GC and
   replication-timing folders.
2. **Chromosome X file names.** 3.0.0 names X files after `impute_info` column 1, while production
   uses `chr23`. A mismatch sends X down the SNP6 path silently. To close: add `chrX` links for
   the loci and allele files, have `ALLELE_COUNT` emit `_chrX`, and confirm column 1 of
   production's `impute_info.txt`. Closed: the pipeline links `chr23` to `X` in each task.
3. **`subclones.txt` renamed and split.** Breaks key `subclones`, the contract row, the
   `subclones_*/` copies, the refit validator (`app:battenberg/utils.py:43-46`), the FGA table,
   and the CN VCF writer. To close: after `battenberg()`, run `reorder_subclones.py` on
   `_copynumber_extended.txt` and write `<t>_subclones.txt` with an empty-header index column,
   which reproduces today's 68-field layout. Don't rename `output.file`, because
   `callChrXsubclones` hard-codes the 3.0.0 names. Closed: `reorder_subclones.py` rebuilds the
   68-field file.
4. **Raw-data plots renamed.** Breaks `target_png`, `normal_png`, `*_original.png`, and the
   `ascat.R` redraw. To close: rename or link `<t>.tumour.png` and `<t>.germline.png` to the old
   pattern, or change the app's globs in a new app version; port `ascat.R` to the three-column
   `.tab` files or drop the redraw. Ships: the app's globs follow the 3.0.0 names, and the
   pipeline no longer writes `*_original.png`.
5. **Copy-number VCF gone.** To close: vendor `battenberg_CN_to_VCF.pl` with `cgpVcf`, PCAP, and
   `Bio::DB::Sam`, or write a small replacement from the rebuilt `_subclones.txt`. Closed:
   `FINALISE` writes the VCF with `bin/cn_vcf.py`, because `click_wgspost` reads it for the
   Circos plot (inferred, see [Open questions](#open-questions), item 9). `TCN` now holds the total copy number, as [Fixed defects](#fixed-defects) describes.
6. **Caveman inputs lose their sources.** To close: have `caveman_cn_inputs.py` read
   `nMaj1_A + nMin1_A` from the rebuilt `_subclones.txt` instead of the VCF (inferred to give
   identical values), and either take male X from `callChrXsubclones` or point
   `calc_chrX_cn.R` at `Battenberg:::selectFastPcf` and fix its column filter. Closed: the
   Caveman inputs come from the rebuilt table, and male X from `callChrXsubclones`.
7. **No refit entry point.** `battenberg()` can't take a preset rho and psi. To close: run
   `fit.copy.number(use_preset_rho_psi=T, ...)`, `callSubclones()`, `callChrXsubclones()` for a
   male, and the plot steps directly in `REFIT_CN`, then rebuild `_subclones.txt` as in item 3.
   Closed: `REFIT_CN` calls `fit.copy.number` with a preset.
8. **The subclone calls change.** Segment merging, masking to `NA`, GC-corrected LogR, and the 3.0.0
   male X rows change row count, boundaries, and values. `NA` rows likely break the `int()` casts
   in the FGA table and `caveman_cn_inputs.py` (inferred; `app:battenberg/utils.py:131-133`). To
   close: accept the new calls, and decide how to treat masked rows. Ships: accepted, see
   [Breaks that ship](#breaks-that-ship).
9. **The purity and ploidy values change.** Same file and columns, different numbers, and a refit no
   longer returns the requested rho and psi exactly. `brass`, `jabba`, and `clonality` consume
   these values. To close: accept and document, and decide which ploidy to report. Ships:
   accepted, see [Breaks that ship](#breaks-that-ship).
10. **Plots change under the same name.** `distance`, `subclones_chr_*`, and `subclones_png` now
    use the 3.0.0 drawings. To close: nothing beyond telling reviewers who read the plots.
    Ships: accepted, see [Breaks that ship](#breaks-that-ship).
11. **`intermediates.tar.gz` changes content.** It omits `_mutantLogR_gcCorrected.tab`, and its
    files lose the `snpN` column. To close: add `*_gcCorrected.tab` to the `FINALISE` patterns.
    Closed: the tarball holds the GC-corrected LogR.

## The chr18 run

On 2026-10-29, 3.0.0 ran on chr18 of the baseline pair `IID_H216466`, in the local
`battenberg-v2:prod` image (R 4.6.1, Battenberg 3.0.0, impute2 2.3.2). The scripts are in the
workspace: `scripts/run_battenberg3_chr18.R` runs it, and `scripts/compare_chr18.py` prints the
tables below from `data/battenberg3_chr18/`.

The run used these inputs and settings:

- 1.4.1's allele counts (analysis 597659), production's GRCh37d5 panels, loci and problem loci, and
  the upstream GRCh37 GC and replication-timing files.
- Preprocessing ran on autosomes 1-22, because 3.0.0 centres LogR on the mean of the chromosomes it
  gets. Phasing, segmentation, and subclone calling ran on chr18 only.
- The run skipped the purity/ploidy fit. Each candidate solution went straight into the `FRAC_GENOME`
  row, as the force step does today. `fit.copy.number` can't fit one chromosome, and it fails when
  segmentation yields one segment.
- Settings are the `battenberg()` defaults, with fixed seeds.

### Results

| Calls | Segments | Mean total CN | Segment: BAF, LogR, state |
| --- | --- | --- | --- |
| 1.4.1 refit | 1 | 4.00 | 0.501, -0.007, 2+2 |
| 1.5.0 refit | 1 | 4.00 | 0.501, -0.007, 2+2 |
| 3.0.0, either refit solution | 1 | 4.00 | 0.500, 0.006, 2+2 |
| 1.4.0 forced (rho 0.08) | 1 | 2.00 | 0.501, -0.007, 1+1 |
| 3.0.0, forced solution | 1 | 2.00 | 0.500, 0.006, 1+1 |

- **Copy number matches exactly.** 3.0.0 calls the same single segment and the same state as
  production under each solution.
- **Phasing matches wherever a difference could show.** All three versions keep the same 40,933 heterozygous
  SNPs with identical distance from 0.5. Which haplotype each SNP lands on differs, but on a
  balanced chromosome that choice is arbitrary and changes nothing downstream.
- **GC and replication-timing correction is mild on this sample.** It moves chr18's mean LogR from
  -0.0065 to +0.0063 and cuts the spread of 1 Mb bin means from 0.035 to 0.027, a quarter less
  waviness.
- **Preprocessing needs about 35 GB.** Peak memory in the container was 34.9 GiB, for 37.9 million
  loci in each sample. A 16 GB limit failed. The 3.0.0 pipeline must request about 40 GB for this
  step, against 1.5.0's per-chromosome tasks.

### What it doesn't show

The baseline sample is a weak test. In the accepted refit solution, the whole genome has one
allelically imbalanced segment, 0.4 Mb on chr11 at the refit anchor; the other 24 segments sit at
BAF 0.5. The refit and the forced solution read the same balanced genome as 2+2 or 1+1. With no
imbalance, phasing, segmentation, and the subclone caller have nothing to disagree on. Testing them
needs a sample with allele losses, unbalanced gains, and segments that carry two copy-number states,
and a genome-wide run that includes the fit.

## The genome-wide run

On 2026-10-29, 3.0.0 ran genome-wide on `IID_H202874_T03_01_WG01` against
`IID_H202874_N01_01_WG01` (female), whose 1.4.x run is analysis 537217. The run called `battenberg()`
as shipped, with its own purity/ploidy fit, and skipped only allele counting: it reused 1.4.x's
counts. `scripts/run_battenberg3_genome.R` runs it, and `scripts/compare_genome.py` prints the tables
below from `data/battenberg3_H202874_T03/`. Links give the chrX files the names 3.0.0 expects; see
[Open question 5](#open-questions).

This sample tests what the chr18 run couldn't. Phased BAF sits near 0.42/0.58 across the whole
genome at flat LogR, and chr8p carries a clonal one-copy loss at BAF 0 and 1.

### Results

| Version | rho | psi | `ploidy` column of `rho_and_psi.txt` | Final profile's ploidy |
| --- | --- | --- | --- | --- |
| 1.4.x | 0.938 | 2.250 | 2.224 | 2.25 |
| 3.0.0 | 0.994 | 1.880 | 2.441 | 1.74 (`_purity_ploidy.txt`) |

- **Segments agree.** Segment counts per chromosome are close (for example chr8: 69 against 63), and
  the dominant state matches at 98.7% of 27,925 points taken every 100 kb. That state is 1+1
  almost everywhere, and 1+0 on the chr8p loss in both versions.
- **The second state flips from a gain to a loss.** Both versions split almost every segment into
  two states, with the minor state in about 25% of cells. 1.4.x reads the BAF shift as a 2+1 gain in a
  subclone on the autosomes (2,691 Mb) and a 1+0 loss on X. 3.0.0 reads it as a 1+0 loss in a
  subclone everywhere (2,755 Mb). Both fit the data: at flat LogR, a 25% gain and a 25% loss give the same
  BAF shift once the fit moves psi to compensate. So mean total copy number drops from about 2.25
  to 1.74 on every chromosome, and the reported ploidy follows.
- **The `ploidy` column no longer matches the profile.** In 1.4.x, the `FRAC_GENOME` ploidy (2.224)
  agrees with the final profile (2.25). In 3.0.0 it is 2.441, while the profile that 3.0.0 itself
  writes to `_purity_ploidy.txt` says 1.74. The `ploidy` column comes from the grid fit before the
  subclone caller, so in 3.0.0 it describes a clonal profile that 3.0.0 doesn't output. This
  answers [Open question 7](#open-questions): the app must read `_purity_ploidy.txt`.
- **3.0.0 raises purity** from 0.938 to 0.994. The chr8p loss reaches BAF 0 and 1, which supports a
  purity near 1.
- **Memory and time.** Phasing with 4 parallel workers peaked at 24.3 GiB; 8 workers exceeded the
  40 GB limit. Under x86 emulation on an Apple laptop, phasing, the fit, and subclone calling took
  3 hours after preprocessing.

### What it shows about the sample

Neither profile is biologically convincing. A 25% subclone that changes every chromosome by the same
amount, at flat LogR, is more likely an artefact than biology, such as contamination
or a sample mix-up, than either a genome-wide gain or a genome-wide loss. Both versions put a subclone on
almost every segment, and the human review before `finalise` should catch the sample either way. The
gain-or-loss choice comes from the fit, not from the data, so the 1.4.x and 3.0.0 numbers for this
sample can't show which version is closer to the truth.

## Baseline pair on the cluster

On 2026-11-03, 3.0.0 ran all four steps on the baseline pair `IID_H216466` as analysis 605639, with
the same choices as the 1.x analyses: the chr11 refit of 1.5.0, then the force to purity 0.08 and
psi 2.05 of 1.4.0, then `finalise` of the forced solution. The first `subclones` attempt counted
with the Nim counter and took 5 h 30 min. After the switch to `alleleCounter`, a `--restart` run
reused only the BAM metadata step and two finished chromosome counts, and took 1 h 40 min. The
1.4.0 `subclones` step of analysis 597599 took 3 h 56 min.

The following table gives the `FRAC_GENOME` row of each solution as rho, psi, and ploidy:

| Solution | 1.4.0 (597599) | 3.0.0 (605639) |
| --- | --- | --- |
| Original fit | 0.74 / 2.05 / 2.008 | 0.95 / 2.00 / 2.076 |
| chr11 refit, 2+1 | Not run | 0.935 / 3.16 / 3.00 |
| Forced 0.08 / 2.05, finalised | 0.08 / 2.05 / 2.008 | 0.08 / 2.007 / 2.044 |

- **The forced solution agrees.** Isabl reports purity 0.08 for both. It reports ploidy 2.04
  for 3.0.0, against 2.05 for 1.4.0, which reported psi.
- **The unforced purity differs, 0.95 against 0.74.** The genome is flat, so every purity
  explains the data equally well. The somatic mutations put the purity near 0.10, which is why
  1.4.0 forced 0.08.
- **`finalise` published the accepted solution.** The top-level files of 605639 equal those of
  `subclones_rho0.0800_psi2.0500`.

## Project 575

3.0.0 ran on the six WGS pairs of project 575 on the cluster. Each pair's 1.4.0 analysis
finalised the original fit and used neither refit nor force. The workspace script
`scripts/compare_project.py` compares each pair. The following table gives ploidy, with
3.0.0 read from `_purity_ploidy.txt` and 1.4.0 from the `FRAC_GENOME` `ploidy` column:

| 1.4.0 analysis | 3.0.0 analysis | 1.4.0 ploidy | 3.0.0 ploidy |
| --- | --- | --- | --- |
| 595731 | 605896 | 2.96 | 2.95 |
| 595703 | 605897 | 4.67 | 4.49 |
| 595716 | 605898 | 2.90 | 3.11 |
| 595745 | 605899 | 1.91 | 1.92 |
| 595680 | 605900 | 3.56 | 3.55 |
| 595655 | 605901 | 2.96 | 2.84 |

- **The purity agrees** within 0.012 on every pair.
- **The dominant clonal state agrees** on 93-99% of the genome, except on 595716.
- **595716 agrees on 86%.** On chr1, the major and minor states of the two-state segments swap
  over 206 Mb. On chr16, chr19, chr20, and chr22, 1+0 becomes 2+1 over about 100 Mb. 1.4.0's own fit of this sample is
  weak: goodness of fit 63.7%, with a flat distance landscape.
- **595703's 1.4.0 fit is also weak**: goodness of fit 66.1%, at ploidy 4.67.

## Implementation

The `battenberg_3.0.0` branches of `nf-battenberg` and `isabl_apps` implement the decisions
recorded under [Open questions](#open-questions). `README.md` has the stage table, the output
contract, and the parameters. In short: each stage is a short R script in `bin/` that calls the
3.0.0 functions with the `battenberg()` defaults; phasing stays a 23-way scatter and now runs
beside preprocessing; `REFIT_CN` calls `fit.copy.number` with a preset; `FINALISE` also writes the
Caveman inputs and the CN VCF. The image is `ghcr.io/shahcompbio/nf-battenberg:3.0.1`, and the app is `BATTENBERG`
3.0.0, changed in place.

### Fixed defects

- **`finalise` publishes the accepted solution.** It copies the chosen `subclones_*/` over
  `tmpBattenberg/` and publishes its `_subclones.txt`, `_rho_and_psi.txt`, `_purity_ploidy.txt`,
  and plots at the top level, which is what the app reads after success.
- **`forcecn` refits.** Both `refitcn` and `forcecn` run `fit.copy.number(use_preset_rho_psi =
  TRUE)` and `callSubclones`, so the profile, `psi`, and ploidy come from the new fit.
  The pipeline no longer has `rho_psi.py force` or the `.pre_forcecn.txt` backup.
- **The app reports the profile ploidy** from `_purity_ploidy.txt`.
- **`TCN` in the CN VCF holds the total copy number.** 1.4.0 wrote `nMaj1_A` as `TCN`, so a normal
  segment read `TCN=1`. `cn_vcf.py` writes `TCN = nMaj1_A + nMin1_A` and `MCN = nMin1_A`. On the
  baseline pair's 1.4.0 `_subclones.txt`, all 25 records keep their `CHROM`, `POS`, and `END`, and
  the new `TCN` equals the old `TCN + MCN`. Nobody has checked `click_wgspost` against this
  change: its authors built it against the 1.4.0 file, so if it computes the total as `TCN + MCN`, the
  Circos now overstates copy number, and the first real `wgspost` run on 3.0.1 output shows it.

### Breaks that ship

| Break | What changes |
|---|---|
| Source of ploidy | `ploidy` reads `_purity_ploidy.txt`: 1.74 against 2.44 from `FRAC_GENOME` on the genome-wide sample. New optional result key `purity_ploidy`. |
| Plot names | `target_png` and `normal_png` match `<t>.tumour.png` and `<t>.germline.png`. The pipeline no longer writes `*_original.png`. |
| Copy-number VCF | Same name, layout, and index, written by `cn_vcf.py` instead of `cgpVcf`. The header has no `##contig`, `##reference`, or `##vcfProcessLog` lines, and `##source_<date>.1=battenberg_CN_to_VCF.pl_v1.3.1` becomes `##source=nf-battenberg cn_vcf.py`. `REF` is `N`, and masked segments have no record. For a male sample, the chromosome X `NORMAL` is now `./.:1:0`: the 1.4.0 writer took no sex input and always wrote `./.:2:1`. |
| Caveman inputs | Built from the rebuilt `_subclones.txt`: `nMaj1_A + nMin1_A`, masked rows skipped, male X normal copy number 1. Male X rows come from `callChrXsubclones`, which replaces `calc_chrX_cn.R`. |
| Masked segments | Stay `NA` in `_subclones.txt`; the FGA table and the Caveman inputs skip them. |
| `tmpBattenberg/` | Holds the 3.0.0 working files, no allele counts, no impute panels. No step resumes from a 1.x analysis. |
| Reference bundle | Needs `battenberg_wgs_gc_correction_1000g_v3/` and `battenberg_wgs_replic_correction_1000g_v3/` under `refdir`. The pipeline links the `chr23` and `chr_23` files to `X` inside each task. |
| Fixed seeds | Preprocessing and the subclone bootstrap use seed 1, so reruns repeat exactly. `battenberg()` seeds `callSubclones` from the clock. |
| Parameters | `--reference`, `--ignore_contigs_file`, `--scatter_impute`, `--species`, `--assembly`, `--tumor_bai`, `--normal_bai`, `--publish_dir_mode`, and the six panel flags `--impute_info`, `--impute_dir`, `--thousand_genomes_loc`, `--prob_loci`, `--gc_correction_dir`, and `--replic_timing_dir` no longer exist. The app stops passing them. Every panel comes from `--refdir`, which every step requires. The index is `<bam>.bai`. |
| Profiles | `hpc_slurm` and `hpc_lsf` no longer exist. A cluster run passes `-config` with a site file. |
| App settings | `nf_battenberg_revision` no longer exists, and `nf_battenberg` must be a directory. The app no longer writes `prior_outdir` to `nf-params.json`, and the pipeline defaults it to `outdir`. |
| Nextflow report and timeline | Optional results: a missing file leaves the result empty instead of failing the analysis. `app_script` stays required. Without `--outdir`, the trace, report, and timeline go to `results/pipeline_info`. |
| Refit start position | `--start-position` is an integer at the command line. `nf-params.json` holds an integer, and a non-integer value fails before the analysis starts. |
| Refit segment | `refitcn` accepts any position inside a segment (`startpos <= pos <= endpos`), through `Battenberg::suggest_refit`; the app still requires the exact start. |
| Refit fidelity | A refit lands near the preset, within 5 % of the rho and ploidy ranges. The ploidy bounds widen to include the preset. |
| `intermediates.tar.gz` | Also holds `_mutantLogR_gcCorrected.tab`. |
| Genome-wide plot | `<t>_genomewide_cn.png` is a copy of 3.0.0's `<t>_BattenbergProfile_average.png`, which replaces the pipeline's own drawing. Each segment shows the fraction-weighted average of its two copy-number states, so changes in a subclone show. The x-axis counts SNPs, not base pairs; the y-axis runs from 0 to 5; the title gives ploidy, purity, and `PGA.is.clonal` instead of the solution folder. |
| Allele counts | `alleleCounter` with 3.0.0's options replaces the Nim counter that 1.4.0, 1.4.1 and 1.5.0 used. Counts match upstream 3.0.0, and differ from the Nim counter's at about a third of positions, mean depth −0.4 % (measured against 1.5.0). |
| Retries | Only scheduler exits (130-145, 104, missing code) retry, up to 3 attempts at 1x/2x/3x memory and time; an R error fails on the first attempt. |
| Plot slots | `genomewide_cn_plot_01` always holds `subclones_original`, and `_02` to `_05` hold the four newest other solutions, oldest first. Before, the slots held the five oldest, so after a sixth solution the newest attempt didn't show. |
| chrY plot key | `subclones_chr_Y` no longer exists. 3.0.0 draws no per-chromosome plot for Y, so the key was always empty. |
| `versions.yml` | The pipeline no longer writes `pipeline_info/versions.yml`. Nothing read it, and the image tag pins the tools. |

### Validation

The lead ruled out genome-scale runs for this step. These checks ran on 2026-10-30:

- `nextflow lint -o concise .`: no errors.
- `nf-test test`: 4 stub tests pass (`subclones`, `refitcn`, `forcecn`, `finalise`).
- `nextflow run . -stub -profile test --step subclones`: 72 tasks succeed (1 + 46 + 1 + 23 + 1).
- `pytest tests/test_bin.py` and the app's `tests/test_battenberg.py` pass.
- `tests/mock/run.sh`: the real `BATTENBERG_CORE`, `REFIT_CN`, and `FINALISE` scripts in the
  3.0.0 image, on the first 20 Mb of chr18 from the chr18 run, in about 40 seconds:

  | Solution | rho | psi | ploidy |
  |---|---|---|---|
  | `subclones_original` | 0.4200 | 3.9481 | 4.0000 |
  | `forcecn` 0.5 / 3.0 | 0.5000 | 3.9540 | 4.0000 |
  | `refitcn` chr18:18559675 2+1 | 0.6316 | 1.9757 | 2.0000 |

  The rebuilt `_subclones.txt` has 68 fields in every solution. `finalise` of
  `subclones_original`, run after `forcecn`, publishes the original files, not the `forcecn`
  attempt left in `tmpBattenberg/`. The Caveman tumour rows equal `nMaj1_A + nMin1_A`, the
  contamination equals 1 - rho, and `intermediates.tar.gz` holds the GC-corrected LogR.

These numbers check the wiring, not the science: the slice has no copy-number change, so its fit
means nothing. The `refitcn` check uses a copy of the solution with the second segment edited to
look like a 2+1 gain, because no real segment of the slice gives a valid preset.

The cluster runs cover what these checks can't. Analysis 605639 of the
[baseline pair](#baseline-pair-on-the-cluster) and analyses 605896 to 605901 of
[project 575](#project-575) ran the full pipeline on real BAMs, with
the real `PREPROCESS` and `IMPUTE` scripts and the chrX links. Each of the six project 575
results has chrX rows. 605639 also ran `refitcn`, `forcecn`, and `finalise` of a forced solution. Two cases
are still not covered: `callChrXsubclones` for a male, because this document doesn't record the sex
of any of the seven pairs, and masked `NA` rows, because none of the six project 575 results has a
masked segment. The genome-wide run predates the new scripts.

One finding: a preset with rho near 0.015, from asking a balanced segment for 4+3, stops
`fit.copy.number` in `clonal_findcentroid.plot` with `wrong sign in 'by' argument`. The task
fails and publishes nothing. The pipeline's guard accepts any rho in 0 to 1, so a reviewer who picks a
bad segment gets this error instead of a clear message.

## Open questions

Nobody could verify the following on this machine, or they need a decision from the project lead.
Items marked **Decided** record the lead's decision; [Implementation](#implementation) applies
them.

1. **No clean genome-wide test yet.** The chr18 run checks a balanced chromosome only, and the
   genome-wide run's sample has an ambiguous genome-wide signal; see
   [The genome-wide run](#the-genome-wide-run). A sample with clear clonal gains and losses would
   test the fit.
2. **Answered: `impute2` with an empty `-seed`.** The chr18 run shows that `impute2` accepts it
   and uses seed 0, so phasing works and repeats exactly.
3. **Decided: `impute2`** with production panels, no Beagle. Beagle needs a GRCh37 `bref3` panel,
   PLINK maps, a jar, and a Java that accepts `-XX:+UseParallelOldGC`, and `javajre` doesn't
   reach it.
4. **Answered: production `impute_info.txt`.** It names X `X` in column 1, like the upstream file.
   It has three X rows, with the two pseudoautosomal regions flagged `1` and the rest of X flagged
   `0`. Its paths are relative (`impute/...`). Both files list the same 1000 Genomes phase-1
   integrated v3 panels.
5. **Decided: the pipeline links `chr_23` to `chr_X` inside each task, no bundle edits.** The v3 GC
   and replication-timing files name X `chr_23`, while `impute_info.txt` says `X`, so 3.0.0 looks
   for `chr_X` files. On chr18, all 1,042,322 LogR points kept a GC value. The other chromosomes
   still need that coverage check.
6. **Decided: keep the upstream GC correction on.** Values change. The inferred
   `getBAFsAndLogRs()` route would keep today's LogR, but it wouldn't follow upstream.
7. **Answered: which ploidy to report.** The profile-based ploidy in `_purity_ploidy.txt`. In the
   genome-wide run, `FRAC_GENOME` column 3 says 2.44 against a final profile of 1.74.
8. **Decided: accept a refit near the preset, and widen the ploidy bounds around it.** 3.0.0
   searches a window around the preset, so a refit lands close to the requested rho and psi but
   not on them.
9. **Answered, inferred: `wgspost`.** Its tool, `click_wgspost`, reads the CN VCF from
   `--cnv_dir` to draw the Circos plot, so `FINALISE` writes that VCF again and closes break 5.
   Nobody here can read the tool's code. The evidence: a colleague named a VCF as the Circos
   input, and the unmatched `wgspost` variant, which has no Battenberg folder, first prepares a
   copy-number VCF for the Circos step (`info/egreport-circos.md`).
10. **Decided: keep `NA`, and the FGA table, the Caveman inputs, and the CN VCF skip those rows.**
    3.0.0 masks copy-number states larger than `max_allowed_state` as `NA`.
11. **Decided: `callChrXsubclones`; `calc_chrX_cn.R` deleted.** `calc_chrX_cn.R` needed
    cgpBattenberg's `fastPCF.R`, and `callChrXsubclones` already writes the male X rows.
12. **Decided: the `battenberg()` defaults**: segmentation gamma 10, `max_rho` 1.0, grid search
    off, as today. `battenberg_wgs.R` uses gamma 20, `max_rho` 1.02, and grid search on.
13. **Decided: production's `probloci.txt.gz`.** The alternatives were the bundle list and the newer
    list without the MHC region.
14. **Answered: the `#CHR` header.** `getBAFsAndLogRs` renames the first column to `CHR` before it
    reads it, so the 1.4.x counts files work unchanged; the chr18 run read all 46 of them.

### Pre-existing issues, independent of 3.0.0

These don't count toward the breaks, but the project lead should know about them:

- **Fixed in 3.0.0: `forcecn` doesn't refit.** It overwrites only rho and psi in `FRAC_GENOME`
  (`nf:modules/local/refit_cn.nf:41`; `nf:bin/rho_psi.py`), so the `ploidy` result keeps the old
  fit's value. A real forced run shows rho 0.08, psi 2.05, and ploidy 2.0084. The README says the
  step refits (`nf:README.md:127`).
- **Fixed in 3.0.0: after `finalise`, the top-level results likely still describe
  `subclones_original` (inferred).** Only the `subclones` step publishes the top-level `_subclones.txt` and
  `_rho_and_psi.txt` (`nf:main.nf:88-93,144-149`), and the app reads those once the analysis
  succeeds (`app:battenberg/apps.py:251-268`). This affects `purity`, `ploidy`, and `subclones`.
- **Fixed in 3.0.0: the `TCN` field of the CN VCF holds `nMaj1_A`, not the total.** The writer reads
  field 9 as the total (`cgp:bin/battenberg_CN_to_VCF.pl:113`), so a diploid segment shows `TCN=1`.
  `caveman_cn_inputs.py` adds `TCN + MCN`, which happens to give the right total. `cn_vcf.py`
  writes `nMaj1_A + nMin1_A`.
- **Two contamination definitions.** cgpBattenberg writes `2(1-rho) / (2(1-rho) + psi·rho)`;
  the pipeline writes `1 - rho`. Real data shows 0.918 against 0.920.
- **`min_goodness` filters nothing.** The 0.63 setting meets a goodness in percent
  (`cgp:share/battenberg/ascat.R:1474,1480`); `battenberg()` passes the same 0.63
  (`bb:R/battenberg.R:94`).
- **The `frac1` confidence interval is unreliable in both versions.** `reorder_subclones.py`, like
  1.4.0, swaps the two states but not the `frac1_*_0.025` and `frac1_*_0.975` columns
  (`nf:bin/reorder_subclones.py:34-46`). Swapping them wouldn't help: in the mixed segments of
  project 575, `frac1` falls inside its own interval in 33 to 70 % of cases in 1.4.0 and 30 to 55 %
  in 3.0.0, and `frac2` about as often. Nothing in Isabl reads these columns. Left as it is.
- **1.4.0 never deletes its `impute2` chunk files**, so they reach the published `tmpBattenberg/`
  (`Implement.pm:114-115`).
