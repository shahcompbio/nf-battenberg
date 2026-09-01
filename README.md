# nf-battenberg

`nf-battenberg` runs [cgpBattenberg 1.4.0][battenberg] on paired tumour/normal
whole-genome sequencing data to call somatic copy number. It's a Nextflow
DSL2 pipeline: a thin orchestration layer around the `battenberg.pl` analysis
plus a handful of custom post-processing steps.

> **Background.** `nf-battenberg` is a manual fork of
> [`papaemmelab/toil_battenberg`][toil] at branch `cleanup`, commit
> `df113cb` (the last commit of the Toil version), which this repository
> replaces with Nextflow orchestration.

## Requirements

- Nextflow 26.04 or later.
- Docker or Singularity. Every process runs in `papaemmelab/docker-cgp:v1.1`,
  which carries `battenberg.pl`, `FitCopyNumber.R`, `samtools`, `impute2`, R,
  and Python.
- A GRCh37d5 reference FASTA with its `.fai` index, and the five Battenberg
  reference panels (`impute_info`, `impute_dir`, `thousand_genomes_loc`,
  `prob_loci`, `ignore_contigs_file`).

## Architecture

The pipeline is the boundary: `main.nf`, `subworkflows/local/`,
`modules/local/`. The Isabl `BATTENBERG` app sits outside it, writing
`nf-params.json` and reading `outdir` back. `cgpBattenberg` runs inside most
processes, so the diagrams leave it out. Two views:

### Sub-command routes

![nf-battenberg metro map](docs/pipeline.png)

Each colored line is one `--step` sub-command. The three share `READ_BAM_META`,
then run their own process chains into `outdir`. `subclones` seeds
`tmpBattenberg/`; `refitcn`, `forcecn`, and `finalise` read it back.

### Data-flow graph

The process dependency graph. `main.nf` routes on `step`; `scatter_impute`
picks the 23-way `IMPUTE` scatter or inline phasing; `tmpBattenberg/` is the
shared working directory every core process reads and writes.

```mermaid
flowchart LR
    isabl["Isabl BATTENBERG app<br/>writes params, reads outdir"]
    params["nf-params.json"]
    bams["tumour + normal BAM"]
    refs["reference + 5 panels"]
    outdir["outdir"]

    step{"step?"}
    scatter{"scatter_impute?"}

    read["READ_BAM_META"]
    ac["ALLELE_COUNT x46"]
    baf["BAFLOG"]
    imp["IMPUTE x23"]
    core["BATTENBERG_CORE"]
    refit["REFIT_CN"]
    fin["FINALISE"]
    cav["CAVEMAN_INPUTS"]

    tmp[("tmpBattenberg/")]

    isabl --> params
    params --> step
    bams --> read
    bams --> ac
    refs --> baf
    refs --> imp
    refs --> core

    step -->|subclones| ac
    step -->|refit| refit
    step -->|finalise| fin

    read --> ac
    ac --> baf
    baf --> tmp
    baf --> scatter
    scatter -->|yes| imp
    scatter -->|no| core
    tmp --> imp
    imp --> core
    tmp --> core
    core --> outdir

    tmp --> refit
    refit --> outdir
    tmp --> fin
    fin --> outdir
    fin --> cav
    cav --> outdir
    tmp --> outdir
```

### Regenerating the metro map

`docs/pipeline.mmd` is the [nf-metro][nf-metro] source. It renders to a
committed `.svg` and the `.png` this page embeds. The data-flow graph is
inline Mermaid; edit that block in place.

```bash
pipx run nf-metro render docs/pipeline.mmd -o docs/pipeline.svg \
    --mode light --no-dark-mode-css --no-chrome-css --embed-font
npx @resvg/resvg-js-cli --fit-width 1778 docs/pipeline.svg docs/pipeline.png
```

**Data flows:**

- Isabl writes **`nf-params.json`**; `main.nf` reads `step` and routes to one
  of three paths.
- `subclones`: `READ_BAM_META` -> `ALLELE_COUNT` (x46) -> `BAFLOG` ->
  `IMPUTE` (x23) or inline phasing -> `BATTENBERG_CORE`.
- `refitcn` / `forcecn`: `REFIT_CN` resumes from **`tmpBattenberg/`**.
- `finalise`: `FINALISE` resumes from **`tmpBattenberg/`**, then
  `CAVEMAN_INPUTS`.
- Every terminal process writes into **`outdir`**; Isabl reads results back
  from there by glob.
- **`tmpBattenberg/`** is the shared working directory: `BAFLOG` seeds it,
  later steps read and write it, and it's published to `outdir` so the next
  Isabl analysis step can resume from it.
- `scatter_impute = false` runs phasing inside `BATTENBERG_CORE` instead of a
  23-way scatter. It's the fallback if per-chromosome `-index` file isolation
  leaks across work directories.

## Stages

Sample names come from the BAM `SM` tag, not a parameter.

| Sub-command | Runs |
|---|---|
| `subclones` | Allele counts, BAF/LogR, phasing, segmentation, fit, subclones. |
| `refitcn` | Recompute rho/psi from a named segment. Refit and rerun subclones. |
| `forcecn` | Force rho/psi. Refit and rerun subclones. |
| `finalise` | Produce the final CN VCF and Caveman inputs from a chosen solution. |

`subclones` runs `battenberg.pl -p <stage> -index <n>` once per stage:

| # | Stage | Scatter | Process |
|---|---|---|---|
| 1-3 | Allele count | 46 (23 chromosomes x 2 samples) | `ALLELE_COUNT` (Nim counter, replaces cgpBattenberg's `alleleCounter`) |
| 4 | `baflog` | 1 | `BAFLOG` (seeds `tmpBattenberg/`) |
| 5-10 | `imputefromaf` through `plothaplotypes` | 23 (one per chromosome) | `IMPUTE`, or inline in `BATTENBERG_CORE` when `scatter_impute = false` |
| 11-14 | `combinebafs`, `segmentphased`, `fitcn`, `subclones` | 1 | `BATTENBERG_CORE` (fit, call, ASCAT re-plot, subclone-column reorder) |

- `refitcn` / `forcecn` (`REFIT_CN`): delete the `callsubclones` progress
  marker, rerun stage 14 with a new rho/psi, save to `subclones_chr*/` or
  `subclones_rho*/`.
- `finalise` (`FINALISE` then `CAVEMAN_INPUTS`): stage the chosen solution,
  sort the segment files, tar the intermediates, run
  `battenberg.pl -p finalise`, write the Caveman inputs (plus chromosome X
  copy number for a male sample).

### Output contract

Written into `outdir`. `tmpBattenberg/` and the `subclones_*/` solution
directories must persist there for later steps to read back.

| File | From |
|---|---|
| `{tumor}_subclones.txt` | `subclones` |
| `{tumor}_rho_and_psi.txt` (`FRAC_GENOME` line: purity, ploidy) | `subclones`, `refitcn`, `forcecn` |
| `*Tumor*.png` (+ `*_original.png`), `*Germline*.png`, `*distance.png` | `subclones` |
| `*_subclones_chr{1..22,X,Y}.png` | `subclones` |
| `{tumor}_battenberg_cn.vcf.gz`, `intermediates.tar.gz` | `finalise` |
| `CAVEMAN_NCONTAMINATION.txt`, `{tumor}_caveman_{tumour,normal}_cn_input.txt` | `finalise` |
| `subclones_original/`, `subclones_chr*/`, `subclones_rho*/` | `subclones`, `refitcn`, `forcecn` |

## Running locally

The `--step` parameter selects one of four sub-commands: `subclones` (the
default), `refitcn`, `forcecn`, and `finalise`. Run them in that order.
Inspect the `subclones` plots before you run `finalise`.

### Profiles

| Profile | Use |
|---|---|
| `docker` | Local run with Docker. |
| `singularity` | Local run with Singularity. |
| `hpc_slurm` | Slurm executor with Singularity. |
| `hpc_lsf` | LSF executor with Singularity. |
| `test` | Stub inputs from `tests/data/`. |

### subclones

Required parameters:

- **`--tumor_bam`, `--normal_bam`**: indexed WGS BAMs (`.bai` beside each).
- **`--reference`**: GRCh37d5 FASTA (`.fai` beside it).
- **`--sex`**: `MALE` or `FEMALE`.
- **`--impute_info`, `--impute_dir`, `--thousand_genomes_loc`,
  `--prob_loci`, `--ignore_contigs_file`**: the five Battenberg reference
  panels.
- **`--outdir`**: output directory (created if missing).

```bash
nextflow run shahcompbio/nf-battenberg -r main -profile singularity \
    --step subclones \
    --tumor_bam tumour.bam --normal_bam normal.bam \
    --reference gr37.fasta --sex MALE \
    --impute_info impute_info.txt --impute_dir impute/ \
    --thousand_genomes_loc 1000genomesloci/ --prob_loci probloci.txt.gz \
    --ignore_contigs_file ignored-contigs.txt \
    --outdir out/
```

`subclones` writes the copy-number profile, the `rho_and_psi` purity and
ploidy estimate, the per-chromosome plots, and a `tmpBattenberg/` working
directory that the later steps reuse.

### refitcn and forcecn (optional)

Same common inputs as `subclones`, plus:

- **`--prior_outdir`**: the `subclones` output directory to resume from.
- **`--chromosome`, `--start_position`, `--major_allele`,
  `--minor_allele`**: a segment with a known copy-number state (`refitcn`).
- or **`--rho`, `--psi`**: a forced purity and ploidy (`forcecn`).

Run `refitcn` when the purity and ploidy solution is wrong and you can name a
segment whose copy-number state you know:

```bash
nextflow run shahcompbio/nf-battenberg -r main -profile singularity \
    --step refitcn --prior_outdir out/ --outdir out/ \
    --tumor_bam tumour.bam --normal_bam normal.bam \
    --reference gr37.fasta --sex MALE \
    --impute_info impute_info.txt --impute_dir impute/ \
    --thousand_genomes_loc 1000genomesloci/ --prob_loci probloci.txt.gz \
    --ignore_contigs_file ignored-contigs.txt \
    --chromosome 1 --start_position 765595 --major_allele 2 --minor_allele 3
```

`refitcn` writes a new `subclones_chr{chr}_pos{pos}_maj{maj}_min{min}/`
directory. Run it as many times as you need. `forcecn` is the same step but
takes `--rho` and `--psi` directly and writes `subclones_rho{rho}_psi{psi}/`.

### finalise

Same common inputs as `subclones`, plus:

- **`--prior_outdir`**: the `subclones` output directory.
- **`--subclones_dir`**: the solution directory you chose to finalise.
- **`--assembly`, `--species`**: `GRCH37D5`, `HUMAN`.

```bash
nextflow run shahcompbio/nf-battenberg -r main -profile singularity \
    --step finalise --prior_outdir out/ --outdir out/ \
    --tumor_bam tumour.bam --normal_bam normal.bam \
    --reference gr37.fasta --sex MALE \
    --impute_info impute_info.txt --impute_dir impute/ \
    --thousand_genomes_loc 1000genomesloci/ --prob_loci probloci.txt.gz \
    --ignore_contigs_file ignored-contigs.txt \
    --subclones_dir out/subclones_chr1_pos765595_maj2_min3 \
    --assembly GRCH37D5 --species HUMAN
```

`finalise` writes `{tumour}_battenberg_cn.vcf.gz`, `intermediates.tar.gz`, the
Caveman copy-number inputs, and `CAVEMAN_NCONTAMINATION.txt`.

## Isabl Integration

> **Contract.** This section is a strict interface spec between
> `nf-battenberg` and the Isabl `BATTENBERG` app
> (`shahcompbio/isabl_apps`, `apps/battenberg/`). Changing a process output
> filename, a `--step` name, or a profile name requires updating that app in
> lockstep. Source of truth: `apps/battenberg/{apps.py,constants.py,signals.py}`,
> `isabl_apps/nextflow/utils.py`, `isabl_apps/signals.py`.

### Launch sequence

`BattenbergGRCh37.get_command()` calls `create_nextflow_script()`, which
writes `<storage_url>/.script.sh`:

```bash
export NXF_WORK=<nf_workdir>              # + NXF_TMPDIR, NXF_DISABLE_REMOTE_BIN_DIR (CI)
nextflow run <nf_battenberg> \
    -config <storage_url>/nextflow.config \   # isabl copies its own nextflow/base.config here
    -revision <nf_battenberg_revision> \      # a branch, tag or commit -- always passed
    -profile <nf_profile> \                   # hpc_slurm | hpc_lsf | (omitted if unset)
    [-resume] \                               # when the analysis is restarted
    -params-file <storage_url>/nf-params.json \
    -with-trace -with-report
rm -rf .nextflow* <nf_workdir>
```

- `<nf_battenberg>` and `<nf_battenberg_revision>` come from the app's
  `application_settings`, patched per client from `clients.py`. Target:
  `shahcompbio/nf-battenberg` at `main`.
- The `-config` file Isabl injects defines only `iris` and `test` profiles.
  **This repo's `nextflow.config` must keep defining `hpc_slurm` and
  `hpc_lsf`**, or `-profile hpc_slurm` fails.
- The pipeline gets only file paths and scalars: no Isabl API access, no
  Isabl objects.

### Parameter mapping (`nf-params.json`)

| Parameter | Steps | Description |
|---|---|---|
| `step` | all | `subclones` \| `refitcn` \| `forcecn` \| `finalise` |
| `outdir` | all | `analysis.storage_url`, pre-created |
| `tumor_bam`, `normal_bam` | all | Isabl-registered indexed BAMs; `.bai` sits beside each |
| `reference` | all | GRCh37d5 FASTA; `.fai` sits beside it |
| `ignore_contigs_file`, `prob_loci`, `thousand_genomes_loc`, `impute_info`, `impute_dir` | all | the five reference panels |
| `sex` | all | `MALE` \| `FEMALE` |
| `prior_outdir` | refitcn, forcecn, finalise | = `outdir`; resume from the prior `tmpBattenberg/` |
| `chromosome`, `start_position`, `major_allele`, `minor_allele` | refitcn | the named segment |
| `rho`, `psi` | forcecn | forced purity and ploidy |
| `species`, `assembly`, `subclones_dir` | finalise | `HUMAN`, `GRCH37D5`, the chosen solution directory |

### Output contract

Same table as [Stages -> Output contract](#output-contract). Isabl's
`get_analysis_results` resolves every result key by glob. There's no
`pattern:` fallback, so a missing file fails the analysis at status-patch
time.

### Status and signals

- `get_after_completion_status` returns `FINISHED` only for `finalise`;
  every other step returns `IN_PROGRESS`, since a human reviews the
  subclones plots before `finalise` runs.
- `get_analysis_results` tolerates a missing `rho_and_psi.txt` as a partial,
  still-`IN_PROGRESS` result.
- `get_command` refuses to rerun `subclones` if it already produced a
  result, unless `--force`.
- On success, `isabl_apps/signals.py` launches `BrassGRCh37` and
  `CavemanGRCh37` on the same pair; Caveman reads the three `caveman_*` /
  `NCONTAMINATION` outputs.
- On failure, `apps/battenberg/signals.py` resets the analysis to
  `BattenbergGRCh37`, so a restart begins at `subclones`, never
  mid-pipeline.

## Developer notes

```bash
export JAVA_HOME="$HOME/.sdkman/candidates/java/21-tem"   # non-interactive shells

nextflow lint -o concise .                             # strict-syntax check
nf-test test                                             # stub test suite
nextflow run . -stub -profile test --step subclones    # dry run each step
pytest tests/test_bin.py                                 # bin/ self-checks
```

- The dev machine can't run real cgpBattenberg: it needs an amd64 host, the
  100 GB container, the reference panels, and test BAMs. Validate a release
  on the cluster against a known sample.
- The Toil reference implementation: `git log toil-upstream/cleanup`, or
  `papaemmelab/toil_battenberg` on GitHub.
- The Nim allele-counter binaries in `assets/` are x86-64 ELF binaries. They
  run only inside the amd64 cgpBattenberg container; rebuild them from
  `assets/*.nim` for another architecture.
- Commit messages: one line, [Conventional Commits][conventional-commits],
  scope from `SCOPES.md`.

[battenberg]: https://github.com/cancerit/cgpBattenberg/releases/tag/1.4.0
[toil]: https://github.com/papaemmelab/toil_battenberg
[nf-metro]: https://github.com/seqeralabs/nf-metro
[conventional-commits]: https://www.conventionalcommits.org/
