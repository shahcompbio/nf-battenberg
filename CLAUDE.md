# CLAUDE.md

`nf-battenberg` is a Nextflow DSL2 pipeline for cgpBattenberg 1.4.0 WGS
copy-number calling — a fork of `papaemmelab/toil_battenberg`. **`README.md`
is the guide**: requirements, how to run each `--step`, the stage spec, the
architecture diagram, and the full contract with the Isabl `BATTENBERG` app.
Read it before changing anything here.

A few things worth restating for a Claude Code session specifically:

- `nextflow` needs `JAVA_HOME` exported in non-interactive shells:
  `export JAVA_HOME="$HOME/.sdkman/candidates/java/21-tem"`.
- Commits are one line, `conventional-commit`, scope from `SCOPES.md`.
- There's no real cgpBattenberg on this machine (arm64, no reference panels,
  no test BAMs). Verify with `nextflow lint`, `nf-test test`, and
  `-stub -profile test` runs; script-level correctness is cluster-only.
