# Commit scopes

The closed vocabulary for the `<scope>` field in this repository's commit
messages. Pick one from this list. A commit that crosses several scopes has no
scope. Add a scope here when a new architectural boundary appears.

- `subclones`: the main run, with allele counts, BAF/LogR, phasing, segmentation, fit, sub-clones.
- `refitcn`: recompute purity and ploidy from a known segment, then refit.
- `forcecn`: force user-supplied purity and ploidy, then refit.
- `finalise`: the finalise step that publishes the accepted solution and the Caveman inputs.
- `allele-count`: the allele-counter scatter, with the Nim binaries, bucket split, gather.
- `caveman`: the Caveman normal-contamination and copy-number input files.
- `bin`: the stage R scripts and helper scripts under `bin/`.
- `nextflow`: the Nextflow pipeline: `main.nf`, `modules/`, `subworkflows/`, `nextflow.config`.
- `assets`: the bundled Nim allele-counter binaries.
- `docker`: the container image.
- `docs`: `README.md`, `CLAUDE.md`, and other documentation.
- `tests`: the test suite.
- `ci`: continuous-integration configuration.
