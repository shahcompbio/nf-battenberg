# CLAUDE.md

Guidance for Claude Code (claude.ai/code) working in this repository.

## What this is

`nf-battenberg` is a Nextflow DSL2 pipeline that runs **cgpBattenberg 1.4.0**
for WGS tumour/normal copy-number calling. The analysis itself is the Perl
program `battenberg.pl` (package `Sanger::CGP::Battenberg::Implement`) shipped
in the container `papaemmelab/docker-cgp:v1.1`. This pipeline sequences the
`battenberg.pl -p <stage> -index <n>` calls, splices in a faster Nim
allele-counter, and adds the custom post-processing steps (ASCAT optimal-bounds
plot, subclone reordering, rho/psi refit, Caveman CN inputs, chrX CN for males).

It is a **manual fork** of `papaemmelab/toil_battenberg` at branch `cleanup`,
commit `df113cb` — the last commit of the Toil version (GitHub does not allow
that repo to be forked natively). The root commit starts from that point with
the Toil Python 2 package removed. The Toil package remains the reference
implementation: `git log toil-upstream/cleanup` locally, or on GitHub. `STAGES.md`
maps every Nextflow process back to the `jobs.py` / `options.py` logic it ports.

**The only consumer is the Isabl `BATTENBERG` app** (`shahcompbio/isabl_apps`,
`apps/battenberg/`). The contract with it is normative — see "Isabl contract"
below. Do not change process output filenames, the `--step` names, or the
`hpc_slurm` / `hpc_lsf` profile names without updating that app in lockstep.

## Layout

| Path | What |
|------|------|
| `main.nf` | entry workflow; `--step` selects one of four sub-workflows; validates params, builds the shared input channels, threads the `versions` topic and the `output {}` block |
| `subworkflows/local/{subclones,refit,finalise}.nf` | the four sub-commands (`refit.nf` serves both `refitcn` and `forcecn`) |
| `modules/local/*.nf` | the 8 processes (below); each has a real `script:` and a `stub:` that touches the contract filenames |
| `conf/base.config` | per-process `withName:` resources (cores / memory / time), `errorStrategy 'retry'`, `maxRetries 1` |
| `conf/test.config` | points params at `tests/data/` stubs; `scatter_impute = false` |
| `nextflow.config` | manifest, `params {}` defaults, `container`, `profiles` (`docker`, `singularity`, `hpc_slurm`, `hpc_lsf`, `test`) |
| `bin/*.py` | standalone Python 3 helpers (`python-style`, each with a `--self-check`): `allele_gather.py`, `reorder_subclones.py`, `rho_psi.py`, `caveman_cn_inputs.py` |
| `assets/` | `ascat.R`, `calc_chrX_cn.R`, and the two Nim binaries (`allele_count`, `label_position_by_index`) + their `.nim` source |
| `tests/pipeline/main.nf.test` | `nf-test` stub suite (5 tests) |
| `tests/test_bin.py` | runs each `bin/*.py --self-check` |
| `STAGES.md` | the stage specification / contract (source of truth: the code) |
| `SCOPES.md` | closed commit-scope vocabulary for `conventional-commit` |

Commits: one line, `conventional-commit`, scope from `SCOPES.md`.

## The pipeline

`--step subclones` (default) DAG:

```
READ_BAM_META ─▶ ALLELE_COUNT (×46: 23 chr × {tumour,normal}) ─▶ BAFLOG
                                                                    │
        ┌───────────────────────────────────────────────────────────┘
        ▼
  IMPUTE (×23 chr, when scatter_impute)  ─▶  BATTENBERG_CORE
        └─ else the 6 phasing stages run inside BATTENBERG_CORE with `battenberg.pl -t`
```

`--step refitcn` / `forcecn`: `READ_BAM_META ─▶ REFIT_CN` — operates on the
`tmpBattenberg/` of a prior `subclones` run (`--prior_outdir`).
`--step finalise`: `READ_BAM_META ─▶ FINALISE ─▶ CAVEMAN_INPUTS`.

| Process | Scatter | Mem | Ports (jobs.py) |
|---|---|---|---|
| `READ_BAM_META` | 1 | 1G | `get_bam_tag` / `check_tags_match` — SM tags → meta |
| `ALLELE_COUNT` | 46 | 5G | `scatterallele` + `BattenbergProcessAlleleCount` + `gatherallele` (Nim counter, bucket split looped in-task) |
| `BAFLOG` | 1 | 20G | `battenberg.pl -p baflog` + `copy_mutantlogr_to_outdir` + `symlink_impute_files` |
| `IMPUTE` | 23 | 8G | `battenberg.pl -p {imputefromaf,impute,combineimpute,haplotypebafs,cleanuppostbaf,plothaplotypes} -index N` |
| `BATTENBERG_CORE` | 1 | 20G | `battenberg.pl -p {combinebafs,segmentphased,fitcn,subclones}` + `make_optimal_bound_png` (ascat.R) + `reorder_subclones_by_frac` + `subclones_original/` |
| `REFIT_CN` | 1 | 20G | `refitcn()` / `forcecn()` — `rho_psi.py`, `FitCopyNumber.R`, delete progress, `-p subclones`, post-process → `subclones_chr*/` or `subclones_rho*/` |
| `FINALISE` | 1 | 5G | `stage_subclones_intermediates` + `sort_segmentphase_and_fitcn` + `link_intermediates` (tar) + `battenberg.pl -p finalise` |
| `CAVEMAN_INPUTS` | 1 | 8G | `WriteCavemanNormalContamination` + `calc_chrX_cn.R` (male) |

### The `tmpBattenberg/` working directory

cgpBattenberg stages share `--outdir/tmpBattenberg/` and track progress with
touch-files. It is threaded as a channel of a directory: `BAFLOG` emits it,
`IMPUTE` and `BATTENBERG_CORE` consume it with `stageInMode 'symlink'`. It is
published into `outdir` so a later `refitcn` / `forcecn` / `finalise` run (a
separate Isabl analysis-step sharing the same `storage_url`) can resume from it
via `--prior_outdir`.

`params.scatter_impute = false` is the safe fallback: it runs the 6 phasing
stages inside `BATTENBERG_CORE` instead of as a 23-way scatter. Use it if the
per-chromosome `battenberg.pl -index N` file isolation turns out to leak across
separate Nextflow work directories.

## Developing and testing

`nextflow` needs `JAVA_HOME` exported in non-interactive shells (SDKMAN is only
sourced in interactive `~/.zshrc`).

```bash
export JAVA_HOME="$HOME/.sdkman/candidates/java/21-tem"

nextflow lint -o concise .                 # strict-syntax check — must be clean
nf-test test                               # stub suite (5 tests)
nextflow run . -stub -profile test --step subclones    # and refitcn / forcecn / finalise
pytest tests/test_bin.py                    # bin/*.py --self-check
```

**Real cgpBattenberg cannot run on the dev machine** (arm64, ~100 GB container,
no reference panels, no test BAMs). Every `script:` block is a faithful
reconstruction of `jobs.py` marked with `// ponytail:` where behaviour is
uncertain; script-level correctness is a cluster-only validation. Run parity
against `E-H-116873` (see the Toil repo's `pytest.ini`) before trusting a
release.

The Nim binaries are x86-64 ELF — they run only inside the amd64 cgp container,
or rebuild them from `assets/*.nim` (see the Toil repo's `data/README.md`).

## Isabl contract

`shahcompbio/isabl_apps`, `apps/battenberg/apps.py`:
`BattenbergGRCh37` + `RefitCopyNumberGRCh37` + `ForceCopyNumberGRCh37` +
`FinaliseBattenbergGRCh37` — four Isabl applications, one per `--step`, sharing
one `storage_url`. Source of truth for everything below:
`apps/battenberg/{apps.py,constants.py,signals.py}`, `isabl_apps/nextflow/utils.py`,
`isabl_apps/signals.py`.

### How the app launches this pipeline

`get_command()` → `isabl_apps.nextflow.utils.create_nextflow_script()` writes
`<storage_url>/.script.sh`:

```bash
export NXF_WORK=<nf_workdir>              # + NXF_TMPDIR, NXF_DISABLE_REMOTE_BIN_DIR (CI)
nextflow run <nf_battenberg> \
    -config <storage_url>/nextflow.config \   # isabl copies its own nextflow/base.config here
    -revision <nf_battenberg_revision> \      # a branch, tag or commit — always passed
    -profile <nf_profile> \                   # hpc_slurm | hpc_lsf | (omitted if None)
    [-resume] \                               # when the analysis is restarted
    -params-file <storage_url>/nf-params.json \
    -with-trace -with-report
rm -rf .nextflow* <nf_workdir>
```

- `<nf_battenberg>` / `<nf_battenberg_revision>` come from the app's
  `application_settings` (`nf_battenberg`, `nf_battenberg_revision`), patched per
  client from `clients.py` (`NF_BATTENBERG`, `NF_BATTENBERG_REVISION`). Target:
  `shahcompbio/nf-battenberg` @ `main`.
- The `-config` file isabl injects (`isabl_apps/nextflow/base.config`) defines
  only `iris` and `test` profiles. **`hpc_slurm` and `hpc_lsf` must be defined in
  this repo's `nextflow.config`** (they are) — `-profile hpc_slurm` fails
  otherwise.
- If `shahcompbio/nf-battenberg` is private, the isabl runner hosts need
  `~/.nextflow/scm` set up with a GitHub token — nothing in `isabl_apps`
  provides that.

### What the app passes in — `nf-params.json`

Always:

| param | value |
|---|---|
| `step` | `subclones` \| `refitcn` \| `forcecn` \| `finalise` |
| `outdir` | `analysis.storage_url` — pre-created, authoritative output dir |
| `tumor_bam`, `normal_bam` | Isabl-registered indexed WGS BAMs (`self.get_bam(...)`). The `.bai` is expected beside each BAM — no `tumor_bai`/`normal_bai` is passed. |
| `reference` | GRCh37d5 `.fasta`; `.fai` expected beside it |
| `ignore_contigs_file`, `prob_loci`, `thousand_genomes_loc`, `impute_info`, `impute_dir` | the five Battenberg reference-panel paths |
| `sex` | `MALE` \| `FEMALE` (from `target.sample.individual.gender`) |

Step-specific additions:

- `refitcn` / `forcecn` / `finalise`: `prior_outdir` = `outdir` (resume the
  `tmpBattenberg/` already there).
- `refitcn`: `chromosome`, `start_position`, `major_allele`, `minor_allele`.
- `forcecn`: `rho`, `psi`.
- `finalise`: `species` = `HUMAN`, `assembly` = `GRCH37D5`, `subclones_dir` (the
  chosen solution directory, or `<outdir>/subclones_original`).

The pipeline gets **only file paths and scalars** — no Isabl API access, no
Isabl objects.

### What the pipeline must produce — output contract

Written into `outdir`. The app's `get_analysis_results` resolves every result
key by **glob** (there is no `pattern:` fallback), so a missing file fails the
analysis at status-patch time, on the cluster, after the run.

| Isabl result key | file in `outdir` |
|---|---|
| `subclones` | `{tumor_system_id}_subclones.txt` |
| `rho_psi` (+ parsed `purity`, `ploidy`) | `*_rho_and_psi.txt` with a line `FRAC_GENOME<TAB><purity><TAB><ploidy>` |
| `target_png` | `*_Tumor*.png` (excluding `*original*`) |
| `normal_png` | `*_Germline*.png` |
| `distance` | `{tumor_system_id}_distance.png` or `{tumor_system_id}_*distance.png` |
| `caveman_normal_cn` / `caveman_tumour_cn` | `*_caveman_normal_cn_input.txt` / `*_caveman_tumour_cn_input.txt` |
| `subclones_chr_{01..22,X,Y}` (optional) | `*_subclones_chr{1..22,X,Y}.png` |
| `subclones_png` (presence gate while `status != SUCCEEDED`) | `tmpBattenberg/*_subclones_chr*.png` |
| `genomewide_cn_plot_{01..05}` (optional) | the app renders these itself from each `subclones_*/` dir's `*_subclones.txt` |
| `finalise` only | `{tumor}_battenberg_cn.vcf.gz`, `intermediates.tar.gz`, `CAVEMAN_NCONTAMINATION.txt` |

Directories that must persist in `outdir` for later steps and project-merge:
`tmpBattenberg/`, `subclones_original/`, `subclones_chr*/`, `subclones_rho*/`.

### Status / state machine

- `get_after_completion_status`: `finalise` → `FINISHED`; every other step →
  `IN_PROGRESS`. This is deliberate — a human inspects the subclones plots
  before `finalise`.
- `get_analysis_results` tolerates a missing `*_rho_and_psi.txt` (partial
  results, still `IN_PROGRESS`, not an error).
- `get_command` refuses to re-run `subclones` if `subclones_png` already
  resolved, unless `--force`.
- Flow: `subclones` → (manual review) → `refitcn` / `forcecn` (optional,
  iterate) → `finalise`.

### Signals (`isabl_apps/signals.py`, `apps/battenberg/signals.py`)

- On **success** of `BATTENBERG`: auto-launches `BrassGRCh37` + `CavemanGRCh37`
  on the same pair. Caveman consumes the three `*_caveman_*` /
  `CAVEMAN_NCONTAMINATION` outputs — that is why the output contract is
  load-bearing downstream.
- On **failure**: `reset_battenberg_step_on_failure` patches `application_class`
  back to `BattenbergGRCh37`, so a resume/force restarts from `subclones`, never
  mid-pipeline.
- `one_click_genome` includes `BattenbergGRCh37` in the GRCh37 WGS batch.

## Gotchas

- The pipeline never reads a `VERSION` file. `manifest.version` in
  `nextflow.config` is the single source; keep it in step with the Isabl app's
  `VERSION` and the release tag.
- `create_nextflow_script` always emits `-revision`. Pointing the app at this
  repo means its `nf_battenberg_revision` must name a ref that exists here
  (`main` or a tag) — there is no fallback to the default branch.
- Provenance comments (`// Ports toil_battenberg`, `// Values come from the
  toil_battenberg processes dict`) are accurate and intentional — leave them.
