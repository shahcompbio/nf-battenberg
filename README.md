# nf-battenberg

`nf-battenberg` calls somatic copy number from paired tumour/normal
whole-genome sequencing. It runs [cgpBattenberg 1.4.0][battenberg] (the
`battenberg.pl` pipeline) under Nextflow and adds the post-processing
cgpBattenberg omits: an ASCAT re-plot, a subclone reorder, the Caveman
copy-number inputs, and chromosome X copy number for male samples.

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
  [Concordance with the Toil pipeline](#concordance-with-the-toil-pipeline) ·
  [Container](#container) · [Other](#other)

## Requirements

- Nextflow 26.04 or later.
- Docker or Singularity. Every process runs in `shahcompbio/nf-battenberg`,
  built from this repo's `Dockerfile`: cgpBattenberg 1.4.0 (`battenberg.pl`,
  `FitCopyNumber.R`, `fastPCF.R`), `samtools`, `impute2`, R, and Python 3.12
  for `bin/*.py`. See [Container](#container).
- A GRCh37d5 reference FASTA with its `.fai` index, and the five Battenberg
  reference panels: `impute_info`, `impute_dir`, `thousand_genomes_loc`,
  `prob_loci`, `ignore_contigs_file`. Pass `--refdir <dir>` to take all five
  from one bundle by their conventional names (`impute/impute_info.txt`,
  `impute/`, `1000genomesloci/`, `probloci.txt.gz`, `ignored-contigs.txt`), or
  pass any panel flag to override its bundled default.

## Architecture

`main.nf`, `subworkflows/local/`, and `modules/local/` are the pipeline.
`cgpBattenberg` runs inside the processes and doesn't appear in the diagrams.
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
out: `main.nf` branches on `--step`; `--scatter_impute` selects the 23-way
`IMPUTE` scatter (the default) or phasing inside `BATTENBERG_CORE`; and
`tmpBattenberg/` is one directory that every core process reads and writes,
published to `outdir` so a later step can resume from it.

```mermaid
flowchart LR
    params[/"parameters"/]
    bams[/"tumour + normal BAM"/]
    refs[/"reference + panels"/]
    outdir[/"outdir"/]
    tmp[("tmpBattenberg/")]

    step{"--step?"}
    scatter{"--scatter_impute?"}

    read["READ_BAM_META"]
    ac["ALLELE_COUNT x46"]
    baf["BAFLOG"]
    imp["IMPUTE x23"]
    core["BATTENBERG_CORE"]
    refit["REFIT_CN"]
    fin["FINALISE"]
    cav["CAVEMAN_INPUTS"]

    params --> step
    bams --> read
    bams --> ac
    refs --> baf
    refs --> imp
    refs --> core

    step -->|"subclones"| ac
    step -->|"refitcn / forcecn"| refit
    step -->|"finalise"| fin

    read --> ac
    ac --> baf
    baf -->|"create"| tmp
    baf --> scatter
    scatter -->|"true"| imp
    scatter -->|"false"| core
    tmp -->|"read/write"| imp
    imp --> core
    tmp -->|"read/write"| core
    core --> outdir

    tmp -->|"resume"| refit
    tmp -->|"resume"| fin
    refit --> outdir
    fin --> cav
    fin --> outdir
    cav --> outdir
```

*Parallelogram: a pipeline input or output. Cylinder: the shared working
directory. Diamond: a branch on a parameter.*

## Stages

| Sub-command | Runs |
|---|---|
| `subclones` | Allele counts, BAF/LogR, phasing, segmentation, fit, subclones. |
| `refitcn` | Recompute rho/psi from a named segment, then refit and rerun the subclones stage. |
| `forcecn` | Refit and rerun the subclones stage with a supplied rho/psi. |
| `finalise` | Produce the copy-number VCF and the Caveman inputs from a chosen solution. |

The pipeline reads each sample's name from its BAM `SM` tag.

`subclones` runs `battenberg.pl -p <stage> -index <n>` once per stage:

| # | Stage | Scatter | Process |
|---|---|---|---|
| 1-3 | Allele count | 46 (23 chromosomes x 2 samples) | `ALLELE_COUNT`. A Nim counter replaces cgpBattenberg's `alleleCounter`. |
| 4 | `baflog` | 1 | `BAFLOG`. Creates `tmpBattenberg/`. |
| 5-10 | `imputefromaf` through `plothaplotypes` | 23 (one per chromosome) | `IMPUTE`, or inline in `BATTENBERG_CORE` when `--scatter_impute false`. |
| 11-14 | `combinebafs`, `segmentphased`, `fitcn`, `subclones` | 1 | `BATTENBERG_CORE`. Fit, call, ASCAT re-plot, subclone-column reorder. |

`refitcn` and `forcecn` run in `REFIT_CN`: it removes the `callsubclones`
progress marker, reruns stage 14 with the new rho/psi, and saves the result
to `subclones_chr*/` or `subclones_rho*/`. `finalise` runs in `FINALISE` then
`CAVEMAN_INPUTS`: it stages the chosen solution, sorts the segment files,
tars the intermediates, runs `battenberg.pl -p finalise`, and writes the
Caveman inputs (with chromosome X copy number for a male sample).

### Output contract

Every file goes into `--outdir`. `tmpBattenberg/` and the `subclones_*/`
directories stay there too, so a later step can resume from them.

| File | Step |
|---|---|
| `{tumor}_subclones.txt` | `subclones` |
| `{tumor}_rho_and_psi.txt` (the `FRAC_GENOME` line holds purity, ploidy) | `subclones`, `refitcn`, `forcecn` |
| `*Tumor*.png` (and `*_original.png`), `*Germline*.png`, `*distance.png` | `subclones` |
| `*_subclones_chr{1..22,X,Y}.png` | `subclones` |
| `{tumor}_genomewide_cn.png` (also in each `subclones_*/`) | `subclones`, `refitcn`, `forcecn` |
| `{tumor}_battenberg_cn.vcf.gz`, `intermediates.tar.gz` | `finalise` |
| `CAVEMAN_NCONTAMINATION.txt`, `{tumor}_caveman_{tumour,normal}_cn_input.txt` | `finalise` |
| `subclones_original/`, `subclones_chr*/`, `subclones_rho*/` | `subclones`, `refitcn`, `forcecn` |
| `.script.sh`, `pipeline_info/execution_{report,timeline}*.html` | all (the app surfaces these) |

`pipeline_info/` also holds `execution_trace.txt`, `pipeline_dag.html` and
`versions.yml`. `nextflow.config` names all four metric files, so they land next
to the results rather than under Nextflow's timestamped defaults in the launch
directory. The app registers the report and the timeline as optional results:
Nextflow can finish the run and still fail to render them, and a missing
diagnostic must not fail an analysis that produced its data.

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
- **`--reference`**: the GRCh37d5 FASTA, with its `.fai` alongside.
- **`--sex`**: `MALE` or `FEMALE`.
- **`--impute_info`, `--impute_dir`, `--thousand_genomes_loc`,
  `--prob_loci`, `--ignore_contigs_file`**: the five Battenberg reference
  panels.
- **`--outdir`**: the output directory. Nextflow creates it if it's missing.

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

Output: the copy-number profile, the `rho_and_psi` purity and ploidy
estimate, the per-chromosome plots, and the `tmpBattenberg/` directory.

### refitcn and forcecn (optional)

Both take the `subclones` inputs plus:

- **`--prior_outdir`**: the `subclones` output directory to resume from.
- `refitcn`: **`--chromosome`, `--start_position`, `--major_allele`,
  `--minor_allele`**. A segment with a known copy-number state.
- `forcecn`: **`--rho`, `--psi`**. The purity and ploidy to force.

Use `refitcn` when the automatic purity/ploidy solution is wrong and you can
identify a segment with a known copy-number state:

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

`refitcn` writes `subclones_chr{chr}_pos{pos}_maj{maj}_min{min}/`; `forcecn`
writes `subclones_rho{rho}_psi{psi}/`. Repeat with a different segment or
rho/psi to produce another solution.

### finalise

Takes the `subclones` inputs plus:

- **`--prior_outdir`**: the `subclones` output directory.
- **`--subclones_dir`**: the solution directory to finalise.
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

Output: `{tumour}_battenberg_cn.vcf.gz`, `intermediates.tar.gz`, the Caveman
copy-number inputs, and `CAVEMAN_NCONTAMINATION.txt`.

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
- the panel layout under `--refdir` (`impute/impute_info.txt`, `impute/`,
  `1000genomesloci/`, `probloci.txt.gz`, `ignored-contigs.txt`); the app's
  cluster profile sets `params.refdir` to the bundle directory and nothing else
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

1. **Install the app.** The `BATTENBERG` classes at `1.5.0` live on the
   `nf-battenberg` branch of `papaemmelab/isabl_apps` (merge it, or install the
   branch). In that checkout run `isabl-apps update-imports`, then add
   `BATTENBERG` to the client's `INSTALLED_APPLICATIONS` in the Isabl API. That
   is a database action, not a repo change. `isabl_apps` must be importable in
   the environment where `isabl` runs.
2. **Check the cluster profile.** Every site value the pipeline reads lives in
   one file on the app side, `apps/battenberg/iris.config`: the executor and
   partition, the Singularity block, `process.container` (the `.sif` path), and
   `params.refdir` (the panel bundle). Read it and correct the paths for your
   site. To run on a different cluster, copy it to `<cluster>.config` and point
   the app's `nf_config` setting at the copy. Nothing else changes.

   The app resolves one value outside that file: `reference`, from the
   assembly's reference-data registry. `genome_fasta` is normally registered
   already — `conpair`, `bwa_mem` and others use it. Confirm with:

   ```bash
   isabl get-reference GRCh37 --resources
   ```

3. **Place the Singularity image** at the `process.container` path in the
   cluster profile,
   `/data1/shahs3/isabl_data_lake/software/sifs/wgs/nf-battenberg-1.5.0.sif`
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

**Upgrading from an earlier `1.5.0`?** Clear the stored row once per client.
Isabl rejects a stored key the app no longer declares, and a row written before
this change still holds `nf_profile`, `nf_battenberg_sif` and
`battenberg_refdir`. Leave it and the app stops with
`Got unexpected setting 'nf_profile' for 'App Settings'`. A fresh client starts
empty and skips this, as does a later `VERSION`.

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
isabl apps-grch37 battenberg-1.5.0_subclones -p <TUMOR> <NORMAL> --commit

# then, only if the automatic fit needs correcting, one of:
isabl apps-grch37 battenberg-1.5.0_refitcn -p <TUMOR> <NORMAL> \
    -chr <CHR> -pos <STARTPOS> -mja <MAJOR_CN> -mna <MINOR_CN> --commit
isabl apps-grch37 battenberg-1.5.0_forcecn -p <TUMOR> <NORMAL> \
    --rho <PURITY> --psi <PLOIDY> --commit

isabl apps-grch37 battenberg-1.5.0_finalise -p <TUMOR> <NORMAL> \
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
  two runs never share a work directory.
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
| `reference` | all | the GRCh37d5 FASTA; the `.fai` is alongside it |
| `refdir` | all | the Battenberg panel bundle directory; the five panels below default to conventional paths inside it. The app sets it in the cluster profile, not here: `-params-file` outranks a config `params` block, so a value in both would hide the profile's |
| `ignore_contigs_file`, `prob_loci`, `thousand_genomes_loc`, `impute_info`, `impute_dir` | all | the five reference panels; each overrides its `refdir`-derived default when set |
| `sex` | all | `MALE` \| `FEMALE` |
| `prior_outdir` | `refitcn`, `forcecn`, `finalise` | equals `outdir`; the `tmpBattenberg/` to resume from |
| `chromosome`, `start_position`, `major_allele`, `minor_allele` | `refitcn` | the named segment |
| `rho`, `psi` | `forcecn` | the forced purity and ploidy |
| `species`, `assembly`, `subclones_dir` | `finalise` | `HUMAN`, `GRCH37D5`, the chosen solution directory |

### Results and lifecycle

The app matches each result in the [Output contract](#output-contract) by
glob. There's no fallback pattern, so a missing or renamed file fails the
analysis after the run finishes.

- A `finalise` analysis reaches `FINISHED`. Every other step stops at
  `IN_PROGRESS` for a person to review the `subclones` plots.
- A partial run with no `rho_and_psi.txt` yet is a valid `IN_PROGRESS`
  result, not a failure.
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
- **`nf-test test`**: stub run of all four sub-commands (5 tests). The stub
  blocks `touch` the output filenames, so this asserts the process graph and
  the output contract. It sets up the per-step parameters itself.
- **`nextflow run . -stub -profile test --step subclones`**: one stub run.
  `--step subclones` needs nothing else (the `test` profile fills in the
  inputs from `tests/data/`). `refitcn`, `forcecn`, and `finalise` also need
  `--prior_outdir` and their own parameters (`--chromosome`, `--rho`,
  `--subclones_dir`, and so on); `tests/pipeline/main.nf.test` has a working
  set for each.
- **`pytest tests/test_bin.py`**: runs each `bin/*.py --self-check`.

**Real cgpBattenberg, tiny data.** `tests/mini/` is a ~7 MB synthetic
tumour/normal pair (23 short chromosomes, a CN gain on chr2, a loss on chr5)
that runs the actual toolchain in `nf-battenberg:prod`:

```bash
nextflow run . -profile mini --step subclones                        # ~90 s under amd64 emulation
nf-test test --config tests/integration/nf-test.config               # the same run, asserted
```

`subclones`, `forcecn`, and `refitcn` run the real `battenberg.pl`, `impute2`,
and ASCAT R, and they land differential copy-number calls on chr2 and chr5.
`finalise` reaches `battenberg_CN_to_VCF.pl` and then needs a sample with
realistic allelic imbalance. See `tests/mini/README.md`. A cluster run against
a known real sample is still the only check of call accuracy. See
[Concordance with the Toil pipeline](#concordance-with-the-toil-pipeline) for
the one that has run.

### Concordance with the Toil pipeline

One real WGS tumour/normal pair, run through this pipeline at 1.5.0 and through
`toil_battenberg` in production, compared stage by stage:

| stage | result |
|---|---|
| tumour and normal `*_alleleFrequencies_chr11.txt` | byte-identical |
| per-segment `LogR` | bit-identical, all 25 segments |
| haplotyped BAFs, 1,525,510 SNPs | same SNPs, same positions, no genuine difference |
| `BAF` and `BAFphased` in `*.BAFsegmented.txt` | no genuine difference |
| copy-number calls | 25 of 25 segments agree on boundaries, major/minor copy number, and clonal fraction |
| ploidy | 2.96798 against 2.96919 |

The allele counter in `assets/` reproduces the production counts byte for byte,
so the Nim rewrite and the bucket split/gather are sound.

**One value differs: purity, 0.6037 here against 0.6349 in production.** It is
not a defect, and the cause is worth understanding before you compare any two
Battenberg runs.

45.7% of the haplotyped SNPs differ, and every one of them differs by an exact
mirror: 0.517 against 0.483, 0.358 against 0.642, each pair summing to 1.0. That
is the haplotype phase, which impute2 picks per block. No SNP differs any other
way.

Mirrored phase shifts each segment's `BAFseg` mean a little. The largest shift
anywhere in the genome is 0.00454, at `chr11:134348134`. That segment is the
only allelically imbalanced one in this sample, and every other segment sits at
BAF 0.5. ASCAT reads purity out of allelic imbalance, so with a single
informative segment the purity follows that one BAF directly:

```
rho = (2 * BAF - 1) / (1 - BAF)

this run    BAF 0.61594 -> rho 0.603760   (reported 0.603749)
production  BAF 0.62048 -> rho 0.634907   (reported 0.634898)

BAF gap 0.00454 -> rho gap 0.03115, and the reported gap is 0.03115
```

Neither this pipeline nor `toil_battenberg` seeds impute2, so **production does
not reproduce itself either**: the same sample run twice lands on a different
purity for the same reason. Treat a purity difference of this size as phase
noise, and compare copy-number calls and ploidy instead. A sample carrying more
than one imbalanced segment averages the noise away and holds purity much more
tightly.

### Container

`Dockerfile` builds `shahcompbio/nf-battenberg:1.5.0`:

```bash
docker buildx build --target prod --platform=linux/amd64 \
    -t shahcompbio/nf-battenberg:1.5.0 .
```

It copies the cgpBattenberg 1.4.0 toolchain out of a known-good image
(`papaemmelab/docker-cgp:v1.1`, ~3.5 GB, seven CGP pipelines) onto a clean
single-purpose base and adds the Python that `bin/*.py` needs. The result is
about 390 MB.
`docker buildx build --target test` builds it and runs a smoke check
(`battenberg.pl`, `impute2`, `samtools`, `Rscript`, the `copynumber` R
package, `pandas`, `matplotlib`). `docker/RECIPE.md` records the from-source
recipe, for dropping the build-time dependency on `papaemmelab/docker-cgp`
later.

**On HPC.** Compute nodes can't reach Docker Hub, so the pipeline runs a
Singularity image instead. Build the prod image for `linux/amd64`, then:

```bash
docker save shahcompbio/nf-battenberg:1.5.0 -o nf-battenberg-1.5.0.tar
scp nf-battenberg-1.5.0.tar <hpc>:<some dir>/
ssh <hpc> "cd <some dir> && singularity build nf-battenberg-1.5.0.sif \
    docker-archive://nf-battenberg-1.5.0.tar"
```

Put the `.sif` at the `process.container` path in the Isabl app's cluster
profile, `apps/battenberg/iris.config` (default
`/data1/shahs3/isabl_data_lake/software/sifs/wgs/nf-battenberg-1.5.0.sif`).
That profile loads after this repo's `nextflow.config`, so the `.sif` replaces
the Docker tag. The `docker`, `singularity`, and `mini` profiles keep using the
tag for local runs.

Why not build 1.4.0 from source now: it's a 2016-era Sanger stack (Ubuntu
16.04, perl 5.18.4, samtools 0.1.20) with no upstream Dockerfile. cgpBattenberg
3.x does have one, but 3.x is a different pipeline: it takes `-gender` instead
of `-is-male` and runs an extra `gccorrect` stage.

### Other

- The Toil implementation this repo forked from stays as the reference for
  stage behaviour: `papaemmelab/toil_battenberg`, branch `cleanup`.
- The Nim allele-counter binaries in `assets/` are x86-64 ELF. Nextflow stages
  them into each process; rebuild from `assets/*.nim` for another architecture.
- Commit messages: one line, [Conventional Commits][conventional-commits],
  scope from `SCOPES.md`.

[battenberg]: https://github.com/cancerit/cgpBattenberg/releases/tag/1.4.0
[toil]: https://github.com/papaemmelab/toil_battenberg
[isabl]: https://docs.isabl.io/
[conventional-commits]: https://www.conventionalcommits.org/
