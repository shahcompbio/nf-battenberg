# Pipeline architecture

How data moves through `nf-battenberg`. The boundary is the Nextflow pipeline —
`main.nf`, `subworkflows/local/`, `modules/local/`. The Isabl `BATTENBERG` app
is an external actor; `cgpBattenberg` runs inside each process and is not shown.
Each process node is a black box — see `STAGES.md` for what it does internally.

```mermaid
%%{init: {'theme': 'neutral', 'themeVariables': {'edgeLabelBackground': 'rgba(255,255,255,0.72)'}, 'flowchart': {'curve': 'basis'}}}%%
flowchart LR
    %% boundary: sources=params_json,bams,refs sinks=outdir

    isabl{{Isabl BATTENBERG app}}
    params_json[/nf-params.json/]
    bams[/tumour + normal BAM + .bai/]
    refs[/reference + 5 Battenberg panels/]
    outdir[/outdir/]

    subgraph mainnf [main.nf]
        step{step?}
    end

    subgraph subclonesnf [subworkflows/local/subclones.nf]
        scatter{scatter_impute?}
    end

    subgraph modules [modules/local]
        READ_BAM_META([READ_BAM_META<br/>L4-32])
        ALLELE_COUNT([ALLELE_COUNT · x46<br/>L9-50])
        BAFLOG([BAFLOG<br/>L8-62])
        IMPUTE([IMPUTE · x23<br/>L13-57])
        BATTENBERG_CORE([BATTENBERG_CORE<br/>L6-82])
        REFIT_CN([REFIT_CN<br/>L9-70])
        FINALISE([FINALISE<br/>L5-70])
        CAVEMAN_INPUTS([CAVEMAN_INPUTS<br/>L4-45])
    end

    tmpBattenberg[(tmpBattenberg/<br/>progress + BAF/LogR)]

    isabl -->|"writes (apps.py:186)"| params_json
    params_json -->|"step (main.nf:72)"| step
    bams -->|"BAM paths (subclones.nf:25)"| READ_BAM_META
    bams -->|"BAM paths (subclones.nf:35)"| ALLELE_COUNT
    refs -->|"panels (subclones.nf:47)"| BAFLOG
    refs -->|"panels (subclones.nf:63)"| IMPUTE
    refs -->|"panels (subclones.nf:77)"| BATTENBERG_CORE

    step -->|"subclones (subclones.nf:35)"| ALLELE_COUNT
    step -->|"refitcn / forcecn (main.nf:105)"| REFIT_CN
    step -->|"finalise (main.nf:125)"| FINALISE

    READ_BAM_META -->|"sample names (subclones.nf:21)"| ALLELE_COUNT
    ALLELE_COUNT -->|"allele freqs, 46 gathered (subclones.nf:43)"| BAFLOG

    BAFLOG -->|"writes (baflog.nf:24)"| tmpBattenberg
    BAFLOG -->|"mutantLogR.tab (main.nf:85)"| outdir
    BAFLOG -->|"workdir (subclones.nf:58)"| scatter
    scatter -->|"true: per-chr scatter (subclones.nf:59)"| IMPUTE
    scatter -->|"false: phase in core (subclones.nf:85)"| BATTENBERG_CORE

    tmpBattenberg -->|"working dir, chr N (impute.nf:20)"| IMPUTE
    IMPUTE -->|"23 gathered (subclones.nf:69)"| BATTENBERG_CORE
    tmpBattenberg -->|"working dir (battenberg_core.nf:20)"| BATTENBERG_CORE
    BATTENBERG_CORE -->|"CN profile, plots, solution (main.nf:86)"| outdir

    tmpBattenberg -->|"prior run (refit_cn.nf:24)"| REFIT_CN
    REFIT_CN -->|"subclones_chr*/ or subclones_rho*/ (main.nf:119)"| outdir
    tmpBattenberg -->|"prior run (finalise.nf:24)"| FINALISE
    FINALISE -->|"battenberg_cn.vcf.gz, intermediates.tar.gz (main.nf:141)"| outdir
    FINALISE -->|"workdir + cn_vcf (finalise.nf:42)"| CAVEMAN_INPUTS
    CAVEMAN_INPUTS -->|"NCONTAMINATION, caveman cn inputs (main.nf:143)"| outdir

    tmpBattenberg -->|"published (main.nf:90)"| outdir
    outdir -->|"reads results by glob (apps.py:203)"| isabl
```

Shapes: stadium = Nextflow process, cylinder = shared working directory,
hexagon = external actor, parallelogram = value at the boundary, diamond =
routing decision. No colour is significant.

## Branches folded into the diagram

- `sex == MALE` (`main.nf:43`) only adds `calc_chrX_cn.R` inside
  `CAVEMAN_INPUTS`; it changes a value, not the flow.
- The guards that skip a publish when a channel is empty (`main.nf:60-70`) are
  edge conditions, not decisions.
- `IMPUTE` and `BATTENBERG_CORE` write back into `tmpBattenberg/` as they run;
  the diagram shows the working directory being consumed, not the churn.
- `refitcn` / `forcecn` / `finalise` also call `READ_BAM_META` first
  (`refit.nf:20`, `finalise.nf:23`) for the sample names; only the `subclones`
  spine draws that edge.
