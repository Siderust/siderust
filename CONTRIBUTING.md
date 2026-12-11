# Contributing

## Commit messages and pull requests

Use [Conventional Commits 1.0.0](https://www.conventionalcommits.org/en/v1.0.0/) in English:

```text
<type>(<optional scope>): <description>
feat(api): add a feature
fix: correct an error
refactor(core): simplify implementation
feat(api)!: remove an obsolete interface
```

Choose a meaningful type (e.g. feat, fix, docs, refactor, perf, test, build, ci, chore, style or revert). Scopes are optional. For breaking changes, use `!` and explain the impact in the PR and commit body with a `BREAKING CHANGE:` footer where appropriate.

PR titles are checked by Commitizen. When squash merging, keep the validated title as the commit subject. Intermediate commits need not pass CI individually.

Optionally install the pinned tool locally:

```sh
uv tool install commitizen==4.20.1
git add <files>
cz commit
cz check --message "fix: correct an error"
```

Regular `git commit` is also supported. Commitizen is for commit messages only; do not use `cz bump` or `cz changelog` to replace the repository's existing release process.
