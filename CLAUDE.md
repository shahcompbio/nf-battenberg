# CLAUDE.md

`nf-battenberg` is a Nextflow DSL2 pipeline for Battenberg 3.0.0 WGS
copy-number calling, one R script per stage in `bin/` — a fork of
`papaemmelab/toil_battenberg`. **`README.md`
is the guide**: requirements, how to run each `--step`, the stage spec, the
architecture diagram, and the full contract with the Isabl `BATTENBERG` app.
Read it before changing anything here.

A few things worth restating for a Claude Code session specifically:

- `nextflow` needs `JAVA_HOME` exported in non-interactive shells:
  `export JAVA_HOME="$HOME/.sdkman/candidates/java/21-tem"`.
- Commits are one line, `conventional-commit`, scope from `SCOPES.md`.
- Battenberg 3.0.0 runs locally only in the `shahcompbio/nf-battenberg:3.0.0`
  image (amd64, under emulation). Verify with `nextflow lint`, `nf-test test`,
  `-stub -profile test` runs, and `tests/mock/run.sh` (real fit, refit and
  finalise scripts on a chr18 slice, about a minute). A genome-wide run takes
  hours and about 35 GB: don't start one without asking.
