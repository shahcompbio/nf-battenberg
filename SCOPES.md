# Commit scopes

The closed vocabulary for the `<scope>` field in this repository's commit
messages. Pick one from this list. A commit that crosses several scopes has no
scope. Add a scope here when a new architectural boundary appears.

- `subclones`: the main run — allele counts, BAF/LogR, phasing, segmentation, fit, sub-clones.
- `refitcn`: recompute purity and ploidy from a known segment, then refit.
- `forcecn`: force user-supplied purity and ploidy, then refit.
- `finalise`: the finalise step that produces the final copy-number VCF.
- `allele-count`: the allele-counter scatter — Nim binaries, bucket split, gather.
- `caveman`: the Caveman normal-contamination and copy-number input files.
- `bin`: the standalone helper scripts under `bin/`.
- `nextflow`: the Nextflow pipeline — `main.nf`, `modules/`, `subworkflows/`, `nextflow.config`.
- `assets`: bundled R scripts and compiled binaries.
- `cli`: the command-line surface and option parsing.
- `docker`: the container image.
- `docs`: `README.md`, `STAGES.md`, and other documentation.
- `tests`: the test suite.
- `ci`: continuous-integration configuration.
- `deps`: dependency and packaging metadata.
