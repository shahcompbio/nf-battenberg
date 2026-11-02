# nf-battenberg

`nf-battenberg` calls somatic copy number from paired tumour/normal
whole-genome sequencing. It runs the stages of the [Battenberg 3.0.0][battenberg]
R package under Nextflow, one short R script per stage in `bin/`, and adds
what the Isabl app and Caveman read: the 68-field `{tumor}_subclones.txt`, a
genome-wide plot per solution, and the Caveman copy-number inputs.
`docs/battenberg-3.0.0.md` compares the output with the cgpBattenberg 1.4.0
pipeline this one replaced.

> **Background.** This is a manual fork of
> [`papaemmelab/toil_battenberg`][toil] at commit `df113cb` on branch
> `cleanup`, the last Toil version. The fork keeps every analysis stage; only
> the orchestration moved, from Toil to Nextflow.

## Contents

- [Requirements](#requirements)
- [Architecture](#architecture) — [Pipeline routes](#pipeline-routes) ·
  [Execution graph](#execution-graph)
- [Stages](#stages) — [Output contract](#output-contract)
- [Running locally](#running-locally) — [Profiles](#profiles) ·
  [subclones](#subclones) · [refitcn and forcecn](#refitcn-and-forcecn-optional) ·
  [finalise](#finalise)
- [Isabl integration](#isabl-integration) — [Running via Isabl](#running-via-isabl) ·
  [How the app launches the pipeline](#how-the-app-launches-the-pipeline) ·
  [Parameters](#parameters-in-nf-paramsjson) ·
  [Results and lifecycle](#results-and-lifecycle)
- [Developer notes](#developer-notes) — [Tests](#tests) ·
  [Container](#container) · [Other](#other)

## Requirements

- Nextflow 26.04 or later.
- Docker or Singularity. Every process runs in
  `shahcompbio/nf-battenberg:3.0.0`, built from this repo's `Dockerfile`:
  Battenberg 3.0.0 on R 4.6, ASCAT 3.2.0, `impute2` 2.3.2, `samtools`, and
  Python 3.12 with pandas and matplotlib for `bin/*.py`. See
  [Container](#container).
- The Battenberg reference bundle. Pass `--refdir <dir>` to take every panel
  from it by its conventional name, or pass a panel flag to override one:

  | Parameter | Default under `--refdir` |
  |---|---|
  | `--impute_info` | `impute/impute_info.txt` |
  | `--impute_dir` | `impute/` |
  | `--thousand_genomes_loc` | `1000genomesloci/` |
  | `--prob_loci` | `probloci.txt.gz` |
  | `--gc_correction_dir` | `battenberg_wgs_gc_correction_1000g_v3/` (`1000_genomes_GC_corr_chr_<c>.txt.gz`) |
  | `--replic_timing_dir` | `battenberg_wgs_replic_correction_1000g_v3/` (`1000_genomes_replication_timing_chr_<c>.txt.gz`) |

  The three paths in each `impute_info` row are relative, such as
  `impute/ALL_..._chr1_impute.legend`. They resolve against the task
  directory, where the pipeline stages `--impute_dir` as `impute/`.
  Column 1 names the chromosome (`1`..`22`, `X`), and 3.0.0 names its
  per-chromosome files after it. The production bundle names chromosome X
  `chr23` (loci, alleles) and `chr_23` (GC, replication timing); the pipeline
  links those names to `X` inside each task and never edits the bundle.

## Architecture

`main.nf`, `subworkflows/local/`, and `modules/local/` are the pipeline.
The Battenberg R functions run inside the processes and don't appear in the
diagrams.
The Isabl `BATTENBERG` app is the production caller
([Isabl integration](#isabl-integration)); a manual run is the same pipeline
without Isabl.

### Pipeline routes

![nf-battenberg metro map](docs/pipeline.png)

Three lines: `subclones`, `refitcn` / `forcecn`, and `finalise`. Each starts
at `READ_BAM_META`, runs its own processes, and ends at `outdir`. `subclones`
creates the `tmpBattenberg/` working directory; the other steps reuse it.

### Execution graph

The same processes as a data-flow graph. It shows what the route map leaves
out: `main.nf` branches on `--step`, phasing runs beside preprocessing, and
the pipeline publishes `tmpBattenberg/` to `outdir` so a later step can resume from it.

```mermaid
flowchart LR
    params[/"parameters"/]
    bams[/"tumour + normal BAM"/]
    refs[/"reference bundle"/]
    outdir[/"outdir"/]
    tmp[("tmpBattenberg/")]

    step{"--step?"}

    read["READ_BAM_META"]
    ac["ALLELE_COUNT x46"]
    pre["PREPROCESS"]
    imp["IMPUTE x23"]
    core["BATTENBERG_CORE"]
    refit["REFIT_CN"]
    fin["FINALISE"]

    params --> step
    bams --> read
    bams --> ac
    refs --> ac
    refs --> pre
    refs --> imp

    step -->|"subclones"| ac
    step -->|"refitcn / forcecn"| refit
    step -->|"finalise"| fin

    read --> ac
    ac --> pre
    ac --> imp
    pre --> core
    imp --> core
    core -->|"create"| tmp
    core --> outdir

    tmp -->|"resume"| refit
    tmp -->|"resume"| fin
    refit --> outdir
    fin --> outdir
```

*Parallelogram: a pipeline input or output. Cylinder: the published working
directory. Diamond: a branch on a parameter.*

## Stages

| Sub-command | Runs |
|---|---|
| `subclones` | Allele counts, BAF/LogR with GC and replication-timing correction, phasing, segmentation, fit, subclones. |
| `refitcn` | Compute rho/psi from a named segment, then refit around it and call subclones again. |
| `forcecn` | Refit around a supplied rho/psi and call subclones again. |
| `finalise` | Publish the accepted solution, the intermediates, and the Caveman inputs. |

The pipeline reads each sample's name from its BAM `SM` tag. Each R stage is
one script in `bin/` that calls the 3.0.0 functions with the settings of
3.0.0's `battenberg()` wrapper: segmentation gamma 10, `max_rho` 1.0, grid
search off. The wrapper itself isn't used, because it can't refit and phases
every chromosome in one task.

| Stage | Tasks | Process | Battenberg 3.0.0 calls |
|---|---|---|---|
| Allele count | 46 (23 chromosomes x 2 samples) | `ALLELE_COUNT` | None. A Nim counter reads the `chr1`..`chr23` loci and writes `chrX` for index 23. |
| Preprocessing | 1, 40 GB | `PREPROCESS` | `getBAFsAndLogRs`, `gc.correct.wgs` (`bin/battenberg_preprocess.R`). Writes `{tumor}.tumour.png`, `{tumor}.germline.png`. |
| Phasing | 23, one per chromosome | `IMPUTE` | `run_haplotyping` with `impute2` (`bin/battenberg_phase.R`). For a male, only the pseudo-autosomal rows of X phase. Runs beside `PREPROCESS`. |
| Fit | 1 | `BATTENBERG_CORE` | `combine.baf.files`, `segment.baf.phased`, `fit.copy.number`, `callSubclones`, `callChrXsubclones` (male), `make_posthoc_plots`, `cnfit_to_refit_suggestions` (`bin/battenberg_fit.R`). Then `bin/reorder_subclones.py` and `bin/plot_genomewide_cn.py`. |

`refitcn` and `forcecn` run in `REFIT_CN`. It copies `tmpBattenberg/`, reuses
its segmentation, and runs `bin/battenberg_fit.R` with the preset rho and psi:
`fit.copy.number(use_preset_rho_psi = TRUE)` then `callSubclones`. 3.0.0
searches a window of 5 % of the rho and ploidy ranges around the preset, so
the fit lands near the preset, not on it, and 3.0.0 recomputes ploidy from
the new profile. The result goes to `subclones_chr*/` or `subclones_rho*/`.

`finalise` runs in `FINALISE`. It copies the chosen solution over
`tmpBattenberg/` and publishes it as the top-level files Isabl reads, tars the
intermediates, and writes the Caveman inputs: tumour copy number
`nMaj1_A + nMin1_A` per segment, segments without a copy number skipped, and
normal copy number 2, or 1 on X for a male.

The pipeline fixes the preprocessing seed and the subclone bootstrap seed at
1, so a rerun on the same input gives the same output.

### Output contract

Every file goes into `--outdir`. `tmpBattenberg/` and the `subclones_*/`
directories stay there too, so a later step can resume from them.
`tmpBattenberg/` holds the 3.0.0 working files of the latest attempt. It holds
no allele counts and no impute panels.

| File | Step |
|---|---|
| `{tumor}_subclones.txt`: 68 fields, rebuilt from `_copynumber_extended.txt`, masked segments `NA` | `subclones`, `finalise` |
| `{tumor}_rho_and_psi.txt`: the `FRAC_GENOME` row holds purity as `rho` | `subclones`, `finalise` |
| `{tumor}_purity_ploidy.txt`: `purity ploidy psi`, the profile ploidy that Isabl reports | `subclones`, `finalise` |
| `{tumor}.tumour.png`, `{tumor}.germline.png`, `{tumor}_distance.png`, `{tumor}_BattenbergProfile_{average,subclones}.png`, `{tumor}_copynumberprofile.png`, `{tumor}_nonroundedprofile.png`, `{tumor}_alleleratio.png`, `{tumor}_coverage.png`, `{tumor}_chr*_heterozygousData.png` | `subclones` |
| `{tumor}_subclones_chr{1..22,X}.png` | `subclones`, `finalise` (the solution's) |
| `{tumor}_genomewide_cn.png`, also in each `subclones_*/` | `subclones`, `refitcn`, `forcecn`, `finalise` |
| `subclones_original/`, `subclones_chr*/`, `subclones_rho*/`: the plots, `_rho_and_psi.txt`, `_purity_ploidy.txt`, `_subclones.txt`, `_copynumber*.txt` | `subclones`, `refitcn`, `forcecn` |
| `intermediates.tar.gz`, `CAVEMAN_NCONTAMINATION.txt`, `{tumor}_caveman_{tumour,normal}_cn_input.txt` | `finalise` |
| `.script.sh`, `pipeline_info/execution_{report,timeline}*.html` | all (the app surfaces these) |

Gone since 1.5.0: `{tumor}_battenberg_cn.vcf.gz`, `*_original.png`, the
`*Tumor*.png` and `*Germline*.png` names, and the top-level
`{tumor}_mutantLogR.tab`. No step resumes from a 1.x `tmpBattenberg/`.

## Running locally

Run the steps in the order below. `refitcn` and `forcecn` correct the
purity/ploidy solution; run `finalise` once the `subclones` plots look right.

### Profiles

| Profile | Use |
|---|---|
| `docker` | Local run with Docker. |
| `singularity` | Local run with Singularity. |
| `hpc_slurm` | Slurm executor with Singularity. |
| `hpc_lsf` | LSF executor with Singularity. |
| `test` | Stub inputs from `tests/data/`. |

`hpc_slurm` and `hpc_lsf` set the executor and nothing else, so a cluster that
needs a partition, an account, or a Singularity cache also needs `-config` with
a site file. See [Isabl integration](#isabl-integration) for the one the
`BATTENBERG` app ships.

### subclones

Required parameters:

- **`--tumor_bam`, `--normal_bam`**: indexed WGS BAMs, each with its `.bai`
  alongside.
- **`--sex`**: `MALE` or `FEMALE`.
- **`--refdir`**, or each panel flag from [Requirements](#requirements).
- **`--outdir`**: the output directory. Nextflow creates it if it's missing.

```bash
nextflow run shahcompbio/nf-battenberg -r main -profile singularity \
    --step subclones \
    --tumor_bam tumour.bam --normal_bam normal.bam --sex MALE \
    --refdir battenberg/ --outdir out/
```

Output: the copy-number profile, the purity and ploidy in `rho_and_psi` and
`purity_ploidy`, the plots, and the `tmpBattenberg/` directory.

### refitcn and forcecn (optional)

Both take the BAMs, `--sex` and `--impute_info` (or `--refdir`) plus:

- **`--prior_outdir`**: the `subclones` output directory to resume from.
- `refitcn`: **`--chromosome`, `--start_position`, `--major_allele`,
  `--minor_allele`**. A segment with a known copy-number state.
- `forcecn`: **`--rho`, `--psi`**. The purity and ploidy to force.

Use `refitcn` when the automatic purity/ploidy solution is wrong and you can
identify a segment with a known copy-number state:

```bash
nextflow run shahcompbio/nf-battenberg -r main -profile singularity \
    --step refitcn --prior_outdir out/ --outdir out/ \
    --tumor_bam tumour.bam --normal_bam normal.bam --sex MALE \
    --refdir battenberg/ \
    --chromosome 1 --start_position 765595 --major_allele 2 --minor_allele 3
```

`refitcn` writes `subclones_chr{chr}_pos{pos}_maj{maj}_min{min}/`; `forcecn`
writes `subclones_rho{rho}_psi{psi}/`. Repeat with a different segment or
rho/psi to produce another solution. The fit lands near the requested
rho/psi, not on it: read the new `_rho_and_psi.txt` and `_purity_ploidy.txt`.

### finalise

Takes the BAMs and `--sex` plus:

- **`--prior_outdir`**: the `subclones` output directory.
- **`--subclones_dir`**: the solution directory to finalise.

```bash
nextflow run shahcompbio/nf-battenberg -r main -profile singularity \
    --step finalise --prior_outdir out/ --outdir out/ \
    --tumor_bam tumour.bam --normal_bam normal.bam --sex MALE \
    --refdir battenberg/ \
    --subclones_dir out/subclones_chr1_pos765595_maj2_min3
```

Output: the solution's `_subclones.txt`, `_rho_and_psi.txt`,
`_purity_ploidy.txt` and plots at the top level, `intermediates.tar.gz`, the
Caveman copy-number inputs, and `CAVEMAN_NCONTAMINATION.txt`.

## Isabl integration

[Isabl][isabl] is a lab data platform. Its `BATTENBERG` app
(`papaemmelab/isabl_apps`, `apps/battenberg/`) turns a registered
tumour/normal pair into one `nextflow run`, waits for it, and registers the
output files as analysis results. That app is the pipeline's only production
caller.

The following are a contract with that app. Change one and the app breaks
until someone updates it to match:

- any output filename in the [Output contract](#output-contract), including
  the per-solution `*_genomewide_cn.png`
- the `--step` values
- the panel layout under `--refdir` (see [Requirements](#requirements)). The
  app's cluster profile sets `params.refdir` to the bundle directory and
  nothing else
- the process names in `nextflow.config`. A cluster profile on the app side
  overrides `process.container` and can select a process by name, so a rename
  silently drops that override.

The app does not use the `hpc_slurm` or `hpc_lsf` profiles. It passes its own
cluster profile with `-config`, which sets the executor itself. Those profiles
remain for a manual run.

Source of truth on the app side:
`apps/battenberg/{apps.py,constants.py,signals.py}`,
`isabl_apps/nextflow/utils.py`, `isabl_apps/signals.py`.

### Running via Isabl

#### One-time setup, per Isabl client

`isabl apps-*` only lists an app once the API knows about it. Before the first
run:

1. **Install the app.** The `BATTENBERG` classes at `3.0.0` live on the
   `battenberg_3.0.0` branch of `papaemmelab/isabl_apps` (merge it, or install
   the branch). In that checkout run `isabl-apps update-imports`, then add
   `BATTENBERG` to the client's `INSTALLED_APPLICATIONS` in the Isabl API. That
   is a database action, not a repo change. `isabl_apps` must be importable in
   the environment where `isabl` runs.
2. **Check the cluster profile.** Every site value the pipeline reads lives in
   one file on the app side, `apps/battenberg/iris.config`: the executor and
   partition, the Singularity block, `process.container` (the `.sif` path), and
   `params.refdir` (the panel bundle). Read it and correct the paths for your
   site. To run on a different cluster, copy it to `<cluster>.config` and point
   the app's `nf_config` setting at the copy. Nothing else changes. The bundle
   at `refdir` must hold the two 3.0.0 folders,
   `battenberg_wgs_gc_correction_1000g_v3/` and
   `battenberg_wgs_replic_correction_1000g_v3/`, beside the 1.x panels.

3. **Place the Singularity image** at the `process.container` path in the
   cluster profile,
   `/data1/shahs3/isabl_data_lake/software/sifs/wgs/nf-battenberg-3.0.0.sif`
   (see [Container](#container)).
4. **Clone this repo to shared storage** at the app's `nf_battenberg` path:

   ```bash
   git clone git@github.com:shahcompbio/nf-battenberg.git \
       /data1/shahs3/isabl_data_lake/software/nf-battenberg
   ```

   Every account that runs an analysis reads this clone, so it must be readable
   by all of them, the Isabl service account included. Nothing else needs
   credentials or network at run time.

There is no `patch-settings` step. Every setting the app needs is a default in
`apps/battenberg/apps.py`, so the app runs with an empty settings row.

**Stored row with a removed key?** Isabl rejects a stored key the app no
longer declares; 3.0.0 no longer declares `reference`. A new `VERSION` starts
with an empty row, so this only bites a row written for 3.0.0 before the key
went away. The app then stops with
`Got unexpected setting '<key>' for 'App Settings'`. Clear the row once per
client:

```bash
python -c "
from isabl_apps.apps import BattenbergGRCh37
BattenbergGRCh37().patch_application_settings()
"
```

`patch_application_settings` replaces a client's settings dict rather than
updating it, so calling it with no arguments empties the row. That is the point
here. It needs an administrator account.

#### Testing a pipeline branch

Store `nf_battenberg` for the client to run a clone other than the shared one:
your own checkout, a branch, or a revision nobody has deployed yet. It is
the only key you pass, and every other value keeps its code default, so this
overrides the pipeline path and nothing else:

```bash
python -c "
from isabl_apps.apps import BattenbergGRCh37
BattenbergGRCh37().patch_application_settings(
    nf_battenberg='/data1/<you>/repos/nf-battenberg',
)
"
```

Three things to check before you launch:

- the `isabl_apps` that `isabl` imports is the checkout holding
  `apps/battenberg/iris.config`; run `isabl-apps update-imports` in it
- the account that submits the job can read your clone. `validate_settings`
  checks this at staging, not on the node
- that account can read the `.sif` named by `process.container`. Read access is
  enough. To test a different image, edit that one line in your own checkout of
  `iris.config`, since `nf_config` resolves there

Stage without `--commit` first and read `<analysis dir>/.script.sh`; it names
the clone and the config it resolved.

**The row belongs to the client, not to you.** Everyone launching `BATTENBERG`
on that client runs your clone until you clear it. When the test finishes, call
`patch_application_settings()` with no arguments to empty the row again.

To deploy a new pipeline revision: check it out in the clone, rebuild the
matching `.sif`, put it in place, edit `process.container` in
`apps/battenberg/iris.config`, and repeat step 1.

```bash
git -C /data1/shahs3/isabl_data_lake/software/nf-battenberg fetch --tags
git -C /data1/shahs3/isabl_data_lake/software/nf-battenberg checkout <ref>
```

The clone's checked-out ref is the pin. `nf_battenberg_revision` only applies
when `nf_battenberg` names an `org/repo` project instead of a directory.

#### The four steps

Run them in order. The command name is `battenberg-<version>_<step>`; the group
is `apps-<assembly>`. Review the `subclones_*/` plots before `finalise`.

```bash
isabl apps-grch37 battenberg-3.0.0_subclones -p <TUMOR> <NORMAL> --commit

# then, only if the automatic fit needs correcting, one of:
isabl apps-grch37 battenberg-3.0.0_refitcn -p <TUMOR> <NORMAL> \
    -chr <CHR> -pos <STARTPOS> -mja <MAJOR_CN> -mna <MINOR_CN> --commit
isabl apps-grch37 battenberg-3.0.0_forcecn -p <TUMOR> <NORMAL> \
    --rho <PURITY> --psi <PLOIDY> --commit

isabl apps-grch37 battenberg-3.0.0_finalise -p <TUMOR> <NORMAL> \
    --subclones-directory <SOLUTION_DIR> --commit
#   or --subclones-original instead of --subclones-directory
```

Drop `--commit` for a dry run (creates the analysis, does not submit).
`-p` (`--pairs` for `subclones`, `--pair` for the rest) takes the tumour then
the normal experiment system ID; `subclones` also accepts `-pf` /
`--pairs-from-file`.

### How the app launches the pipeline

`get_command()` writes `<analysis dir>/.script.sh` and submits `bash` on it.
`isabl_apps/nextflow/utils.py:create_nextflow_script` generates the file, so
read that function rather than this block if the two ever disagree:

```bash
#! /bin/bash

set -euo pipefail

export NXF_TMPDIR=$TMPDIR
export NXF_WORK=<scratch root>/<analysis pk>
export PATH=<client bin dir>:$PATH

nextflow run <pipeline> \
	 -config <cluster profile> \
	 -params-file <analysis dir>/nf-params.json \
	 -with-trace \
	 -with-report

rm -rf .nextflow* <scratch root>/<analysis pk>
```

Each placeholder and the setting behind it:

- `<pipeline>` — `nf_battenberg`, the shared clone from setup step 4. Running a
  directory needs no credentials and no network, which is what an org-private
  repo and several accounts leave you with. Set `nf_battenberg` to an
  `org/repo` project instead where the pipeline is public or the site has
  working Nextflow SCM credentials; `nf_battenberg_revision` then adds
  `-revision` and applies only in that case.
- `<cluster profile>` — `nf_config`, by default `apps/battenberg/iris.config`.
  A `-config` file outranks this repo's `nextflow.config`, so it wins on the
  executor, the partition, `process.container` and `params.refdir`. There is no
  `-profile` flag: that file replaces the profile.
- `<scratch root>` — `nf_workdir`. The app appends the analysis primary key, so
  two runs never share a work directory. Each task writes its temporary files
  to `tmp/` in its work directory, not to the node's `/tmp`, so this root needs
  the space.
- `<client bin dir>` — `bindpaths`. On HPC `nextflow` lives in the client's bin
  directory, not on the default PATH.
- `NXF_TMPDIR` appears only when the submitting shell exports `$TMPDIR`.
- Isabl adds `-resume` when it restarts the analysis.
- The pipeline receives file paths and scalars only. It never calls the Isabl
  API.

`set -euo pipefail` puts the `rm -rf` behind a clean exit, so the work
directory survives a failure and `-resume` picks it up. A successful run
deletes it, and a later restart starts over. That costs nothing here:
`refitcn`, `forcecn` and `finalise` resume from the published `tmpBattenberg/`,
not from the Nextflow work directory.
- `head_job.err` reporting `Cannot read project manifest ... Remote resource not
  found` against `api.github.com` means `nf_battenberg` still names an
  `org/repo` project that the run cannot authenticate to. GitHub answers 404,
  not 403, for a repo the caller cannot see. Point it at the clone.

### Parameters in `nf-params.json`

| Parameter | Steps | Value |
|---|---|---|
| `step` | all | `subclones` \| `refitcn` \| `forcecn` \| `finalise` |
| `outdir` | all | the analysis directory, already created |
| `tumor_bam`, `normal_bam` | all | registered indexed BAMs; the `.bai` is alongside each |
| `refdir` | all | the Battenberg panel bundle directory; the six panels below default to conventional paths inside it. The app sets it in the cluster profile, not here: `-params-file` outranks a config `params` block, so a value in both would hide the profile's |
| `prob_loci`, `thousand_genomes_loc`, `impute_info`, `impute_dir`, `gc_correction_dir`, `replic_timing_dir` | all | the six reference panels; each overrides its `refdir`-derived default when set. The app sets none of them |
| `sex` | all | `MALE` \| `FEMALE` |
| `prior_outdir` | `refitcn`, `forcecn`, `finalise` | equals `outdir`; the `tmpBattenberg/` to resume from |
| `chromosome`, `start_position`, `major_allele`, `minor_allele` | `refitcn` | the named segment |
| `rho`, `psi` | `forcecn` | the forced purity and ploidy |
| `subclones_dir` | `finalise` | the chosen solution directory |

### Results and lifecycle

The app matches each result in the [Output contract](#output-contract) by
glob. There's no fallback pattern, so a missing or renamed file fails the
analysis after the run finishes.

- A `finalise` analysis reaches `FINISHED`. Every other step stops at
  `IN_PROGRESS` for a person to review the `subclones` plots.
- A partial run with no `purity_ploidy.txt` yet is a valid `IN_PROGRESS`
  result, not a failure.
- `purity` and `ploidy` come from `{tumor}_purity_ploidy.txt`: the profile
  ploidy, not the `FRAC_GENOME` `ploidy` column of `_rho_and_psi.txt`.
  `IN_PROGRESS` reads `tmpBattenberg/` (the latest attempt); `FINISHED` reads
  the top level (the accepted solution).
- Once `subclones` has a result, Isabl won't rerun it without an explicit
  force.
- On success Isabl launches Brass and Caveman on the pair; Caveman reads the
  `caveman_*` and `NCONTAMINATION` files.
- On failure, Isabl resets the analysis to the first step, so a restart
  begins at `subclones`.

## Developer notes

### Tests

Most local checks verify the DAG wiring, the strict Nextflow syntax, and the
`bin/` scripts, not the science:

```bash
export JAVA_HOME="$HOME/.sdkman/candidates/java/21-tem"   # Nextflow needs this in non-interactive shells
```

- **`nextflow lint -o concise .`**: strict-syntax check on every `.nf` file.
- **`nf-test test`**: stub run of all four sub-commands (4 tests). The stub
  blocks `touch` the output filenames, so this asserts the process graph and
  the output contract. It sets up the per-step parameters itself.
- **`nextflow run . -stub -profile test --step subclones`**: one stub run.
  `--step subclones` needs nothing else (the `test` profile fills in the
  inputs from `tests/data/`). `refitcn`, `forcecn`, and `finalise` also need
  `--prior_outdir` and their own parameters (`--chromosome`, `--rho`,
  `--subclones_dir`, and so on); `tests/pipeline/main.nf.test` has a working
  set for each.
- **`pytest tests/test_bin.py`**: runs each `bin/*.py --self-check`.

**Real 3.0.0, small data.** `tests/mock/run.sh` runs the real
`BATTENBERG_CORE`, `REFIT_CN` (`forcecn` and `refitcn`) and `FINALISE`
scripts in the 3.0.0 image on the first 20 Mb of chromosome 18 from a local
chr18 run, in under a minute. It checks the rebuilt 68-field table, that a
refit lands within the search window of its preset, that `finalise` publishes
the accepted solution and not the latest attempt, and the Caveman inputs:

```bash
PYTHON=<python with pandas> tests/mock/run.sh [CHR18_WORK_DIR] [OUT_DIR]
```

It doesn't cover `PREPROCESS`, `IMPUTE`, or chromosome X; a genome-wide run
is still the check of those.

### Container

`Dockerfile` builds `shahcompbio/nf-battenberg:3.0.0`:

```bash
docker buildx build --target prod --platform=linux/amd64 \
    -t shahcompbio/nf-battenberg:3.0.0 .
```

It installs Battenberg 3.0.0 from GitHub at a pinned commit, with ASCAT 3.2.0,
`impute2` 2.3.2 (checksum pinned), `alleleCounter`, `samtools`, and Python 3
with pandas and matplotlib from Ubuntu 24.04. It needs no build context. The
result is about 365 MB. `docker buildx build --target test` builds it and runs
a smoke check (`impute2`, `samtools`, `library(Battenberg)`, `pandas`,
`matplotlib`).

**On HPC.** Compute nodes can't reach Docker Hub, so the pipeline runs a
Singularity image instead. Build the prod image for `linux/amd64`, then:

```bash
docker save shahcompbio/nf-battenberg:3.0.0 -o nf-battenberg-3.0.0.tar
scp nf-battenberg-3.0.0.tar <hpc>:<some dir>/
ssh <hpc> "cd <some dir> && singularity build nf-battenberg-3.0.0.sif \
    docker-archive://nf-battenberg-3.0.0.tar"
```

Put the `.sif` at the `process.container` path in the Isabl app's cluster
profile, `apps/battenberg/iris.config` (default
`/data1/shahs3/isabl_data_lake/software/sifs/wgs/nf-battenberg-3.0.0.sif`).
That profile loads after this repo's `nextflow.config`, so the `.sif` replaces
the Docker tag. The `docker` and `singularity` profiles keep using the tag for
local runs.

### Other

- The Toil implementation this repo forked from stays as the reference for
  stage behaviour: `papaemmelab/toil_battenberg`, branch `cleanup`.
- The Nim allele-counter binaries in `assets/` are x86-64 ELF. Nextflow stages
  them into each process; rebuild from `assets/*.nim` for another architecture.
- Commit messages: one line, [Conventional Commits][conventional-commits],
  scope from `SCOPES.md`.

[battenberg]: https://github.com/Wedge-lab/battenberg/releases/tag/v3.0.0
[toil]: https://github.com/papaemmelab/toil_battenberg
[isabl]: https://docs.isabl.io/
[conventional-commits]: https://www.conventionalcommits.org/
