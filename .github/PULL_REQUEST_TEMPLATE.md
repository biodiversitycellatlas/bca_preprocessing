<!--
# biodiversitycellatlas/bca_preprocessing pull request

Many thanks for contributing to biodiversitycellatlas/bca_preprocessing!

Please fill in the appropriate checklist below (delete whatever is not relevant).
These are the most common things requested on pull requests (PRs).

Remember that PRs should be made against the dev branch, unless you're preparing a pipeline release.

Learn more about contributing: [CONTRIBUTING.md](https://github.com/biodiversitycellatlas/bca_preprocessing/tree/master/.github/CONTRIBUTING.md)
-->

## PR checklist

- [ ] This comment contains a description of changes (with reason).
- [ ] If you've fixed a bug or added code that should be tested, add tests!
- [ ] If you've added a new tool - have you followed the pipeline conventions in the [contribution docs](https://github.com/biodiversitycellatlas/bca_preprocessing/tree/master/.github/CONTRIBUTING.md)
- [ ] Make sure your code lints (`nf-core pipelines lint`).
- [ ] Ensure the test suite passes (`bash tests/run_tests.sh`; CI runs it on every PR, see [tests/README.md](https://github.com/biodiversitycellatlas/bca_preprocessing/tree/dev/tests/README.md)).
- [ ] Ensure an example still runs (`nextflow run main.nf -profile docker,test -c examples/10x/conf/spis_10x_parameters.config`; CI runs the examples on PRs to `main`).
- [ ] Usage Documentation in `docs/usage.md` is updated.
- [ ] Output Documentation in `docs/output.md` is updated.
- [ ] `CHANGELOG.md` is updated.
- [ ] `README.md` is updated (including new tool citations and authors/contributors).
