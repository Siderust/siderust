# Contributing

Use [Conventional Commits 1.0.0](https://www.conventionalcommits.org/en/v1.0.0/) in English, with optional scopes and breaking-change markers. Preserve the PR title and meaningful body when squash merging.

Install `uv tool install commitizen==4.20.1` and use `cz commit` locally. CI validates PR titles.

Commitizen is the sole supported release-version and changelog generator. Do not edit release version fields or generated changelog sections manually. From a clean release branch with all tags:

```sh
cz bump --dry-run --check-consistency
cz bump --yes --check-consistency
```

The hook synchronizes explicitly registered workspace manifests, internal dependency constraints, local lockfiles and release metadata to the version chosen by Commitizen. Review the release commit and run the existing release checks before publishing the local tag. If squash merging, recreate the tag on the validated merged commit using `cz version --project --tag`. Existing publication and validation workflows remain in force. Pre-1.0 breaking changes use minor increments.

Initialize the shared DevOps tooling with `git submodule update --init --recursive` before using Commitizen. Preserve the Conventional Commit PR title as the merge commit subject.

For new modules, dependency changes and Cargo features, follow the [portability policy](doc/reference/portability.md#maintaining-the-matrix) and update the affected rows and checks in the same PR.
