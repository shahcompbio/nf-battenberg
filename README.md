# nf-battenberg

A Nextflow DSL2 pipeline that runs [cgpBattenberg 1.4.0][battenberg] for
whole-genome tumour/normal copy-number calling.

cgpBattenberg does the analysis: the pipeline sequences its
`battenberg.pl -p <stage>` calls, swaps in a faster allele counter, and adds
the post-processing steps (an ASCAT optimal-bounds plot, subclone reordering,
a rho/psi refit, Caveman copy-number inputs, chromosome X copy number for
males).

`nf-battenberg` is a manual fork of [`papaemmelab/toil_battenberg`][toil] at
branch `cleanup`, commit `df113cb`, the last commit of the Toil version. It
replaces the Toil orchestration with Nextflow and keeps the analysis stages
unchanged.

## Requirements

- Nextflow 26.04 or later.
- Docker or Singularity. Every process runs in `papaemmelab/docker-cgp:v1.1`,
  which carries `battenberg.pl`, `FitCopyNumber.R`, `samtools`, `impute2`, R,
  and Python.
- A GRCh37d5 reference FASTA with its `.fai` index, and the five Battenberg
  reference panels (`impute_info`, `impute_dir`, `thousand_genomes_loc`,
  `prob_loci`, `ignore_contigs_file`).

## Run it

The `--step` parameter selects one of four sub-commands: `subclones` (the
default), `refitcn`, `forcecn`, and `finalise`. Run them in that order. Inspect
the `subclones` plots before you run `finalise`.

### Step 1: subclones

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

Each BAM needs its `.bai` beside it, and the reference needs its `.fai` beside
it. `subclones` writes the copy-number profile, the `rho_and_psi` purity and
ploidy estimate, the per-chromosome plots, and a `tmpBattenberg/` working
directory that the later steps reuse.

### Step 2: refit the copy number (optional)

Run `refitcn` when the purity and ploidy solution is wrong and you can name a
segment whose copy-number state you know. Pass the same inputs as `subclones`,
point `--prior_outdir` at the `subclones` output, and add the segment:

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

### Step 3: finalise

Pass `--subclones_dir` with the solution directory you chose:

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

## Profiles

| Profile | Use |
|---|---|
| `docker` | local run with Docker |
| `singularity` | local run with Singularity |
| `hpc_slurm` | Slurm executor with Singularity |
| `hpc_lsf` | LSF executor with Singularity |
| `test` | stub inputs from `tests/data/` |

## Stages

Sample names come from the BAM `SM` tag, not a parameter.

| Sub-command | Does |
|---|---|
| `subclones` | full run: allele counts, BAF/LogR, phasing, segmentation, fit, subclones |
| `refitcn` | recompute rho/psi from a known segment, refit, re-run subclones |
| `forcecn` | force user-supplied rho/psi, re-run subclones |
| `finalise` | take a chosen subclones solution and produce the final CN VCF and Caveman inputs |

`subclones` runs `battenberg.pl -p <stage> -index <n>` once per stage, in this
order:

| # | Stage | Scatter | Reproduces |
|---|---|---|---|
| 1-3 | allele count | 46 (23 chromosomes x 2 samples) | replaces cgpBattenberg's `alleleCounter` with a Nim allele counter (`ALLELE_COUNT`) |
| 4 | `baflog` | 1 | seeds `tmpBattenberg/` (`BAFLOG`) |
| 5-10 | `imputefromaf` through `plothaplotypes` | 23 (one per chromosome) | phasing (`IMPUTE`, or inline in `BATTENBERG_CORE` when `scatter_impute = false`) |
| 11-14 | `combinebafs`, `segmentphased`, `fitcn`, `subclones` | 1 | fit and call (`BATTENBERG_CORE`), plus an ASCAT optimal-bounds re-plot and a subclone-column reorder (cgpBattenberg lists the lower-fraction subclone first; the pipeline swaps it) |

`refitcn` and `forcecn` (`REFIT_CN`) both delete `battenberg.pl`'s
`callsubclones` progress marker and re-run stage 14 with a new rho/psi, then
save the result into its own `subclones_chr*/` or `subclones_rho*/` directory
— `refitcn` computes rho/psi from the named segment, `forcecn` takes them
directly. `finalise` (`FINALISE` then `CAVEMAN_INPUTS`) stages the chosen
solution, sorts the segment files, tars the intermediates, runs
`battenberg.pl -p finalise`, then writes the Caveman copy-number inputs (and,
for a male sample, the chromosome X copy number cgpBattenberg skips).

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

## Architecture

The boundary is this pipeline — `main.nf`, `subworkflows/local/`,
`modules/local/`. The Isabl `BATTENBERG` app is an external actor;
`cgpBattenberg` runs inside each process and isn't shown. Each process node is
a black box; the preceding "Stages" section says what it does internally.

```mermaid
flowchart LR
    %% boundary: sources=params_json,bams,refs sinks=outdir

    isabl{{Isabl BATTENBERG app}}
    params_json[/nf-params.json/]
    bams[/tumour + normal BAM + bai/]
    refs[/reference + 5 Battenberg panels/]
    outdir[/outdir/]

    subgraph mainnf ["main.nf"]
        step{step?}
    end

    subgraph subclonesnf ["subworkflows/local/subclones.nf"]
        scatter{scatter_impute?}
    end

    subgraph modules ["modules/local"]
        READ_BAM_META([READ_BAM_META])
        ALLELE_COUNT([ALLELE_COUNT x46])
        BAFLOG([BAFLOG])
        IMPUTE([IMPUTE x23])
        BATTENBERG_CORE([BATTENBERG_CORE])
        REFIT_CN([REFIT_CN])
        FINALISE([FINALISE])
        CAVEMAN_INPUTS([CAVEMAN_INPUTS])
    end

    tmpBattenberg[(tmpBattenberg working dir)]

    isabl -->|writes| params_json
    params_json -->|step| step
    bams --> READ_BAM_META
    bams --> ALLELE_COUNT
    refs --> BAFLOG
    refs --> IMPUTE
    refs --> BATTENBERG_CORE

    step -->|subclones| ALLELE_COUNT
    step -->|"refitcn or forcecn"| REFIT_CN
    step -->|finalise| FINALISE

    READ_BAM_META -->|sample names| ALLELE_COUNT
    ALLELE_COUNT -->|allele freqs, gathered| BAFLOG

    BAFLOG -->|writes| tmpBattenberg
    BAFLOG -->|mutantLogR.tab| outdir
    BAFLOG --> scatter
    scatter -->|"true: per-chromosome scatter"| IMPUTE
    scatter -->|"false: phase inside core"| BATTENBERG_CORE

    tmpBattenberg -->|reads/writes| IMPUTE
    IMPUTE -->|gathered| BATTENBERG_CORE
    tmpBattenberg -->|reads/writes| BATTENBERG_CORE
    BATTENBERG_CORE -->|"CN profile, plots, solution"| outdir

    tmpBattenberg -->|prior run| REFIT_CN
    REFIT_CN -->|solution dir| outdir
    tmpBattenberg -->|prior run| FINALISE
    FINALISE -->|"cn.vcf.gz, intermediates"| outdir
    FINALISE --> CAVEMAN_INPUTS
    CAVEMAN_INPUTS -->|caveman inputs| outdir

    tmpBattenberg -->|published| outdir
    outdir -->|reads results by glob| isabl
```

Shapes: stadium = Nextflow process, cylinder = shared working directory,
hexagon = external actor, parallelogram = value at the boundary, diamond =
routing decision.

`scatter_impute = false` is the safe fallback: it runs stages 5-10 inside
`BATTENBERG_CORE` instead of as a 23-way scatter. Use it if the per-chromosome
`battenberg.pl -index N` file isolation turns out to leak across separate
Nextflow work directories.

## Isabl contract

The only consumer of this pipeline is the Isabl `BATTENBERG` app
(`shahcompbio/isabl_apps`, `apps/battenberg/`). Don't change process output
filenames, the `--step` names, or the `hpc_slurm` / `hpc_lsf` profile names
without updating that app in lockstep. Source of truth:
`apps/battenberg/{apps.py,constants.py,signals.py}`,
`isabl_apps/nextflow/utils.py`, `isabl_apps/signals.py`.

### Launch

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

`<nf_battenberg>` and `<nf_battenberg_revision>` come from the app's
`application_settings`, patched per client from `clients.py`. Target:
`shahcompbio/nf-battenberg` at `main`. The `-config` file Isabl injects
defines only `iris` and `test` profiles, so **this repo's `nextflow.config`
must keep defining `hpc_slurm` and `hpc_lsf`** or `-profile hpc_slurm` fails.

### Params in: `nf-params.json`

Always: `step`, `outdir` (`analysis.storage_url`, pre-created), `tumor_bam`,
`normal_bam` (Isabl-registered indexed BAMs; each BAM's `.bai` sits beside it,
not passed separately), `reference` (its `.fai` sits beside it),
`ignore_contigs_file`, `prob_loci`, `thousand_genomes_loc`, `impute_info`,
`impute_dir`, `sex`.

Step-specific: `refitcn` / `forcecn` / `finalise` add `prior_outdir` (=
`outdir`, so the pipeline resumes from the `tmpBattenberg/` already there).
`refitcn` adds `chromosome`, `start_position`, `major_allele`, `minor_allele`.
`forcecn` adds `rho`, `psi`. `finalise` adds `species`, `assembly`,
`subclones_dir`.

The pipeline gets only file paths and scalars: no Isabl API access, no Isabl
objects.

### Status and signals

`get_after_completion_status` returns `FINISHED` only for `finalise`; every
other step returns `IN_PROGRESS`, since a human reviews the subclones plots
before `finalise` runs. `get_analysis_results` resolves every result key by glob (no
`pattern:` fallback) and tolerates a missing `rho_and_psi.txt` as a partial,
still-`IN_PROGRESS` result. `get_command` refuses to re-run `subclones` if it
already produced a result, unless `--force`.

On success, `isabl_apps/signals.py` launches `BrassGRCh37` and `CavemanGRCh37`
on the same pair; Caveman reads the three `caveman_*` / `NCONTAMINATION`
outputs. On failure, `apps/battenberg/signals.py` resets the analysis to
`BattenbergGRCh37` so a restart begins at `subclones`, never mid-pipeline.

## Develop

```bash
export JAVA_HOME="$HOME/.sdkman/candidates/java/21-tem"   # non-interactive shells

nextflow lint -o concise .                             # strict-syntax check
nf-test test                                             # stub test suite
nextflow run . -stub -profile test --step subclones    # dry run each step
pytest tests/test_bin.py                                 # bin/ self-checks
```

The dev machine can't run real cgpBattenberg. It needs an amd64 host, the
100 GB container, the reference panels, and test BAMs. Validate a release on
the cluster against a known sample; the Toil reference implementation is
`git log toil-upstream/cleanup`, or `papaemmelab/toil_battenberg` on GitHub.

The Nim allele-counter binaries in `assets/` are x86-64 ELF binaries. They run
only inside the amd64 cgpBattenberg container; rebuild them from
`assets/*.nim` for another architecture.

Commit messages: one line, [Conventional Commits][conventional-commits], scope
from `SCOPES.md`.

[battenberg]: https://github.com/cancerit/cgpBattenberg/releases/tag/1.4.0
[toil]: https://github.com/papaemmelab/toil_battenberg
[conventional-commits]: https://www.conventionalcommits.org/
