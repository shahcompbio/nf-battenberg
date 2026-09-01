# Battenberg pipeline — stage specification

The contract the Nextflow pipeline implements. Derived from the Toil reference
implementation — `toil_battenberg/jobs.py`, `toil_battenberg/commands.py:run_toil`,
and `toil_battenberg/options.py` in `papaemmelab/toil_battenberg` at the fork
commit `df113cb` (see the root commit and the `toil-upstream` remote). When this
document and the code disagree, the code wins — update this document in the same
edit.

## What the pipeline does

Runs **cgpBattenberg 1.4.0** for WGS tumour/normal copy-number calling. The
analysis is the Perl program `battenberg.pl` (package
`Sanger::CGP::Battenberg::Implement`), shipped in the container
`papaemmelab/docker-cgp:v1.1` under
`/opt/bundle/lib/perl5/auto/share/module/Sanger-CGP-Battenberg-Implement/battenberg`
(this path also holds `FitCopyNumber.R` and `fastPCF.R`).

The pipeline runs `battenberg.pl -p <stage> -index <n>` once per stage, splices
a faster Nim allele-counter into the middle, and adds custom post-processing.

## Sub-commands

Four entry points. Each needs its own working area. `subclones` is the main
run; the other three operate on an existing `--outdir` from a prior `subclones`
run and are driven by an analyst inspecting the copy-number plots.

| Sub-command | Purpose |
|---|---|
| `subclones` | full run: allele counts → BAF/LogR → phasing → segmentation → fit → subclones |
| `refitcn` | recompute rho/psi from a known segment, refit, re-run subclones |
| `forcecn` | force user-supplied rho/psi, re-run subclones |
| `finalise` | take a chosen subclones solution, produce the final CN VCF and Caveman inputs |

## Inputs

### Common (all sub-commands)

| Input | Type | Maps to |
|---|---|---|
| `tumor_bam` (+ `.bai`) | file | `battenberg.pl -tumbam`; `SM`/`PL`/`AS`/`SP` header tags read |
| `normal_bam` (+ `.bai`) | file | `battenberg.pl -normbam` |
| `reference` (+ `.fai`) | file | `battenberg.pl -reference <ref>.fai` |
| `impute_info` | file | `battenberg.pl -impute-info` |
| `impute_dir` | dir | symlinked into `tmpBattenberg/impute/` |
| `thousand_genomes_loc` | dir | holds `1000genomesloci2012_chr<n>.txt`; `battenberg.pl -thousand-genomes-loc` |
| `prob_loci` | file | `battenberg.pl -prob-loci` |
| `ignore_contigs_file` | file | `battenberg.pl -ignore-contigs-file` |
| `sex` | `MALE` \| `FEMALE` | `-is-male` flag when `MALE`; triggers chrX handling in finalise |
| `outdir` | dir | all outputs; `tmpBattenberg/` created under it |
| `path_battenberg` | path | default is the in-container path above; provides `FitCopyNumber.R`, `fastPCF.R` |

Sample names are **derived from the BAM `SM` tag**, not passed
(`options.py:get_bam_tag`).

### `refitcn` only

`chromosome` (1–22), `start_position` (int), `major_allele` (0–7),
`minor_allele` (0–7). rho and psi are **computed**, not passed — see
`bin/rho_psi.py`.

### `forcecn` only

`rho` (0 < rho ≤ 1), `psi` (> 0).

### `finalise` only

`subclones_dir` (a chosen `subclones_*` directory under `outdir`),
`species` (`HUMAN`), `assembly` (`GRCH37D5`). `platform` is derived from the
BAM `PL` tag, default `Illumina`.

## The `subclones` DAG

Strictly linear. Each stage completes before the next starts. `battenberg.pl`
tracks completion with touch-files in
`tmpBattenberg/progress/Sanger::CGP::Battenberg::Implement::battenberg_<stage>.<n>`.

| # | Stage | Scatter (`steps`) | Mem | Runtime (min) | `battenberg.pl`? |
|---|---|---|---|---|---|
| 1 | `scatterallele` | 46 | 5G | 90 | no — Nim `label_position_by_index` + bucket split |
| 2 | `allelecount` | dynamic (N buckets) | 5G | 90 | no — Nim `allele_count` |
| 3 | `gatherallele` | 46 | 5G | 90 | no — concat + write progress touch-file |
| 4 | `baflog` | 1 | 20G | 360 | yes |
| 5 | `imputefromaf` | 23 | 5G | 90 | yes |
| 6 | `impute` | 23 | 8G | 360 | yes (impute2) |
| 7 | `combineimpute` | 23 | 5G | 90 | yes |
| 8 | `haplotypebafs` | 23 | 5G | 90 | yes |
| 9 | `cleanuppostbaf` | 23 | 5G | 90 | yes |
| 10 | `plothaplotypes` | 23 | 5G | 90 | yes |
| 11 | `combinebafs` | 1 | 5G | 90 | yes |
| 12 | `segmentphased` | 1 | 5G | 90 | yes |
| 13 | `fitcn` | 1 | 20G | 360 | yes |
| 14 | `subclones` | 1 | 20G | — | yes |

### Scatter index convention

- `steps == 46` (`scatterallele`, `gatherallele`): index 1–23 = **tumour** BAM,
  chromosome = index; index 24–46 = **normal** BAM, chromosome = index − 23.
  (23 = chr 1–22 + X.)
- `steps == 23` (`imputefromaf` … `plothaplotypes`): index = chromosome 1–23,
  passed straight to `battenberg.pl -index`. Both samples handled internally.
- `steps == 1`: single job, index 1.

### `battenberg.pl` command (stages 4–14)

```
battenberg.pl -p <stage> -index <n> -outdir <outdir>
  -normbam <normal_bam> -tumbam <tumor_bam>
  -reference <reference>.fai
  -prob-loci <prob_loci> -ignore-contigs-file <ignore_contigs_file>
  -thousand-genomes-loc <thousand_genomes_loc> -impute-info <impute_info>
  [-is-male]
```

### Allele-count scatter (stages 1–3) — replaces cgpBattenberg's `alleleCounter`

Per `(sample, chromosome)` = 46 units:

1. **`label_position_by_index`** (`data/label_position_by_index`, Nim): reads
   `<thousand_genomes_loc>/1000genomesloci2012_chr<chr>.txt` and the BAM
   `.bai`, estimates the read count at each locus, writes
   `<sample>_split_chr<chr>.txt` with columns `chr, position, count`.
2. Bucket the loci so each bucket holds ≈ 1e9 estimated reads
   (`bucket = ceil(cumsum(count) / 1_000_000_000)`); write `split.<bucket>.txt`
   per bucket.
3. **`allele_count`** (`data/allele_count`, Nim, uses `hts-nim` + `hileup`):
   per bucket, pileup A/C/G/T + good-depth at the bucket's loci (mapq ≥ 35,
   baseq ≥ 20, overlap-aware), write `counts.<bucket>.txt`
   (`--no-header` unless bucket 1).
4. **Gather** (`bin/allele_gather.py`): natural-sort and concatenate
   `counts.*.txt` → `<sample>_alleleFrequencies_chr<chr>.txt`; write the
   `battenberg_allelecount.<index>` progress touch-file so `battenberg.pl`
   skips its own allele counting.

## Custom steps (not `battenberg.pl`)

| Step | Source | Tool | Effect |
|---|---|---|---|
| allele gather | `jobs.py` `gatherallele` | `bin/allele_gather.py` | see above |
| copy `mutantLogR` | `jobs.py` `copy_mutantlogr_to_outdir` | hardlink | after `baflog`: `tmpBattenberg/<tumor>_mutantLogR.tab` → `outdir/` |
| symlink impute panel | `jobs.py` `symlink_impute_files` | symlink | after `baflog`: `impute_dir/*` → `tmpBattenberg/impute/` |
| optimal-bounds plot | `jobs.py` `make_optimal_bound_png` | `assets/ascat.R` | after `subclones`: re-plot each `*Tumor*.png` with recomputed LogR y-axis bounds; keep the original as `*_original.png` |
| reorder subclones | `jobs.py` `reorder_subclones_by_frac` | `bin/reorder_subclones.py` | after `subclones`: in `<tumor>_subclones.txt`, per solution A–F, swap sub-clone columns so the higher-fraction sub-clone is listed first (cgpBattenberg ordering bug) |
| save solution dir | `jobs.py` `save_subclones_intermediates` | copy | after `subclones`/`refitcn`/`forcecn`: copy the subclones outputs (`SUBCLONES_PATTERNS`) into `subclones_original/` \| `subclones_chr{c}_pos{p}_maj{M}_min{m}/` \| `subclones_rho{rho:.4f}_psi{psi:.4f}/` |
| forcecn rho/psi edit | `jobs.py` `forcecn` | `bin/rho_psi.py` | back up `<tumor>_rho_and_psi.txt` → `*.pre_forcecn.txt`, rewrite the `FRAC_GENOME` row columns 1–2 with the forced rho/psi |
| refitcn | `jobs.py` `refitcn` + `options.py` `compute_rho_psi` | `bin/rho_psi.py` + `<path_battenberg>/FitCopyNumber.R` | compute rho/psi from a known segment, re-run FitCopyNumber.R with 11 fixed params + the computed rho/psi (cwd = `tmpBattenberg`) |
| delete progress file | `jobs.py` `delete_subclones_progress_file` | `os.unlink` | remove `battenberg_callsubclones.0` so `subclones` re-runs after refit/force |
| sort segphased + fitcn | `jobs.py` `sort_segmentphase_and_fitcn` | `sort` | before finalise: position-sort `<tumor>.BAFsegmented.txt` and `<tumor>.logRsegmented.txt`, keeping the header |
| stage chosen solution | `jobs.py` `stage_subclones_intermediates` | hardlink | before finalise: hardlink the chosen `subclones_dir/*` back into `tmpBattenberg` |
| tar intermediates | `jobs.py` `link_intermediates` | `tar` | before finalise: collect `*BAF.tab *LogR.tab *BAFsegmented.txt *logRsegmented.txt` → `outdir/intermediates.tar.gz` |
| Caveman normal contamination | `jobs.py` `WriteCavemanNormalContamination` | `bin/caveman_cn_inputs.py` | `CAVEMAN_NCONTAMINATION.txt` = `1 − rho` |
| Caveman CN inputs | `jobs.py` `WriteCavemanNormalContamination` | `bin/caveman_cn_inputs.py` | parse `<tumor>_battenberg_cn.vcf.gz` → per-segment total CN for tumour (Σ FORMAT fields 1:3) and normal (FORMAT field 1) → `<tumor>_caveman_{tumour,normal}_cn_input.txt` |
| chrX CN (male) | `jobs.py` `WriteCavemanNormalContamination` | `assets/calc_chrX_cn.R` | male only: segment chrX LogR with `selectFastPcf` (gamma = 25·MAD), convert to integer CN via ploidy/cellularity from `<tumor>_rho_and_psi.txt`, append chrX segments to tumour; normal chrX CN forced to 1 |

## `refitcn` / `forcecn` / `finalise` flows

**`refitcn`** — single unit:
`bin/rho_psi.py` computes rho/psi from `<tumor>_subclones.txt` at the given
segment → `FitCopyNumber.R` with the computed values → delete
`callsubclones.0` progress → `battenberg.pl -p subclones -index 1` →
optimal-bounds plot + reorder subclones + save to
`subclones_chr{c}_pos{p}_maj{M}_min{m}/`.

**`forcecn`** — single unit:
`bin/rho_psi.py` backs up and rewrites the `FRAC_GENOME` row with `--rho`/`--psi`
→ delete `callsubclones.0` progress → `battenberg.pl -p subclones -index 1` →
optimal-bounds plot + reorder subclones + save to
`subclones_rho{rho:.4f}_psi{psi:.4f}/`.

**`finalise`** — two units, sequential:
1. stage the chosen `subclones_dir` into `tmpBattenberg` → sort
   `BAFsegmented`/`logRsegmented` → tar intermediates →
   `battenberg.pl -p finalise -index 1 -protocol WGS -assembly <A> -species <S> -platform <P>`.
2. Caveman inputs: `CAVEMAN_NCONTAMINATION.txt`, `caveman_{tumour,normal}_cn_input.txt`,
   and (male) `calc_chrX_cn.R`.

## Output contract

The caller collects results by globbing `--outdir`. These filenames and the
`tmpBattenberg/` + solution-directory layout must not change.

### `outdir/`

- `<tumor>_mutantLogR.tab`
- `<tumor>_rho_and_psi.txt` — the `FRAC_GENOME` line: column 1 = purity,
  column 2 = ploidy
- `<tumor>_rho_and_psi.pre_forcecn.txt` (forcecn backup)
- `<tumor>_subclones.txt`
- `*Tumor*.png` (+ `*_original.png`), `*Germline*.png`, `*distance.png`,
  `*_subclones_chr{1..22,X,Y}.png`
- `<tumor>_battenberg_cn.vcf.gz` (finalise; Caveman input)
- `CAVEMAN_NCONTAMINATION.txt`,
  `<tumor>_caveman_{tumour,normal}_cn_input.txt`,
  `<tumor>_caveman_cn_file_chrX.txt` (male)
- `intermediates.tar.gz` — `*BAF.tab`, `*LogR.tab`, `*BAFsegmented.txt`,
  `*logRsegmented.txt`
- `subclones_original/` and `subclones_chr…/` / `subclones_rho…/` — each holds
  `SUBCLONES_PATTERNS`: `*_subclones_*.png`, `*_rho_and_psi.txt`,
  `*_subclones.txt`

### `outdir/tmpBattenberg/` (cgpBattenberg working directory)

`<tumor>_mutantLogR.tab`, `<tumor>_mutantBAF.tab`, `<tumor>_rho_and_psi.txt`,
`<tumor>_subclones.txt`, `<sample>_alleleFrequencies_chr<n>.txt`,
`<tumor>.BAFsegmented.txt`, `<tumor>.logRsegmented.txt`, `*Tumor*.png`,
`progress/…` touch-files, `impute/` (symlinks). `refitcn` reads
`<tumor>_subclones.txt` back from here.

## Nextflow process mapping (hybrid granularity)

| Process | Scatter | Mem | Reproduces |
|---|---|---|---|
| `READ_BAM_META` | 1 | 1G | `get_bam_tag` / `check_tags_match` |
| `ALLELE_COUNT` | (sample, chr) = 46 | 5G | stages 1–3 (bucket loop inside the task) |
| `BAFLOG` | 1 | 20G | stage 4 + copy mutantLogR + symlink impute panel |
| `IMPUTE` | chr = 23 | 8G | stages 5–10 for one chromosome |
| `BATTENBERG_CORE` | 1 | 20G | stages 11–14 + optimal-bounds plot + reorder + save `subclones_original/` |
| `REFIT_CN` | 1 | 20G | `refitcn` / `forcecn` flow |
| `FINALISE` | 1 | 5G | finalise unit 1 |
| `CAVEMAN_INPUTS` | 1 | 8G | finalise unit 2 |

`subclones`: `READ_BAM_META → ALLELE_COUNT[×46] → (gather) → BAFLOG → IMPUTE[×23] → (gather) → BATTENBERG_CORE`.
`refitcn`/`forcecn`: `READ_BAM_META → REFIT_CN`.
`finalise`: `READ_BAM_META → FINALISE → CAVEMAN_INPUTS`.

The `tmpBattenberg/` directory is threaded as a channel: `BAFLOG` emits it,
`IMPUTE` and `BATTENBERG_CORE` consume it with `stageInMode 'symlink'`.
Fallback if the per-chromosome `IMPUTE` split leaks state across work
directories: run stages 5–10 inside `BATTENBERG_CORE` with `battenberg.pl -t`.

## Port status

| Item | State |
|---|---|
| `nextflow lint` (strict syntax) | clean |
| topic channels (`versions`) | done — every process emits `[process, tool, version]`, `main.nf` writes `pipeline_info/versions.yml` |
| workflow outputs (`output {}` block) | done — no `publishDir`; every deliverable published flat to `--outdir` |
| static typing (`nextflow.enable.types`) | **deferred** — needs the type-check loop against a script-verified base. A typed refactor (tuples → records across 8 modules) on script logic not yet run against real cgpBattenberg multiplies risk. Do it after the first successful cluster run. |
| script-level correctness | **unverified** — cgpBattenberg cannot run on the dev machine (arm64, no panels, no test BAMs). Every `script:` block is a faithful reconstruction of `jobs.py`; `stub:` blocks produce the contract filenames. Validate on the cluster against a known sample. |
| `IMPUTE` per-chromosome scatter | structurally in place; `params.scatter_impute = false` routes phasing through `BATTENBERG_CORE` instead. Confirm the `-index` file isolation on the first cluster run. |
| Nim binaries | x86-64; run inside the amd64 cgp container only, or rebuild (`assets/*.nim`). |

## Assets carried unchanged from `toil_battenberg/data/`

| File | Purpose | Notes |
|---|---|---|
| `allele_count` | Nim allele-counter | x86-64 static ELF; rebuild recipe in `data/README.md` (`hts_nim_static_builder`), or run only in the amd64 container |
| `label_position_by_index` | Nim locus read-count estimator | same |
| `ascat.R` | modified cgpBattenberg plot script | args: `<out.png> <mutantLogR.tab> <mutantBAF.tab> <sample_name>` |
| `calc_chrX_cn.R` | chrX integer CN (Battenberg skips chrX) | args: `<fastPCF.R path> <tumor_name> <rundir> <out_file>` |
