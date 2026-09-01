# nf-battenberg

A Nextflow DSL2 pipeline that runs [cgpBattenberg 1.4.0][battenberg] for
whole-genome tumour/normal copy-number calling.

cgpBattenberg does the analysis: the pipeline sequences its
`battenberg.pl -p <stage>` calls, swaps in a faster allele counter, and adds the
post-processing steps (ASCAT optimal-bounds plot, subclone reordering, rho/psi
refit, Caveman copy-number inputs, chromosome X copy number for males).

`nf-battenberg` is a manual fork of [`papaemmelab/toil_battenberg`][toil] at
branch `cleanup`, commit `df113cb`, the last commit of the Toil version. It
replaces the Toil orchestration with Nextflow and keeps the analysis stages
unchanged. `STAGES.md` maps each process back to the code it ports.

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

## Develop

```bash
export JAVA_HOME="$HOME/.sdkman/candidates/java/21-tem"   # non-interactive shells

nextflow lint -o concise .                             # strict-syntax check
nf-test test                                            # stub test suite
nextflow run . -stub -profile test --step subclones    # dry run each step
pytest tests/test_bin.py                                # bin/ self-checks
```

The dev machine can't run real cgpBattenberg. It needs an amd64 host, the
100 GB container, the reference panels, and test BAMs. Validate a release on the
cluster against a known sample. See `CLAUDE.md` for the process reference, the
`tmpBattenberg/` design, and the contract with the Isabl `BATTENBERG` app.

## Documentation

- `STAGES.md`: the stage specification and the map to the Toil code.
- `CLAUDE.md`: architecture, testing, and the Isabl contract.
- `docs/architecture.md`: the pipeline diagram.

## Contributing

See the [contributing guidelines](.github/CONTRIBUTING.md). Commit messages
follow Conventional Commits with a scope from `SCOPES.md`.

[battenberg]: https://github.com/cancerit/cgpBattenberg/releases/tag/1.4.0
[toil]: https://github.com/papaemmelab/toil_battenberg
