# Contributing

Contributions are welcome. Open an [issue] first for a bug or a feature idea.

## Development

1. Clone the repo and create a branch:

        git clone git@github.com:shahcompbio/nf-battenberg.git
        cd nf-battenberg
        git checkout -b short-name-for-the-change

2. Make the change. `CLAUDE.md` describes the architecture, the process
   reference, and the contract with the Isabl `BATTENBERG` app. Keep `STAGES.md`
   in step with the code.

3. Run the checks (see the README "Develop" section for the full set):

        export JAVA_HOME="$HOME/.sdkman/candidates/java/21-tem"
        nextflow lint -o concise .
        nf-test test
        pytest tests/test_bin.py

   Real cgpBattenberg needs the cluster. Note in the pull request whether you
   validated the change against a sample or only stub-tested it.

4. Commit with a [Conventional Commits] message: one line,
   `<type>(<scope>): <summary>`, scope from `SCOPES.md`. Set the template once
   with `git config commit.template .gitmessage`.

5. Bump `manifest.version` in `nextflow.config` when the change warrants a
   release, following [semantic versioning], and tag the release.

6. Open a [pull request].

<!-- References -->
[issue]: https://github.com/shahcompbio/nf-battenberg/issues
[pull request]: https://github.com/shahcompbio/nf-battenberg/compare
[Conventional Commits]: https://www.conventionalcommits.org/
[semantic versioning]: https://semver.org/
