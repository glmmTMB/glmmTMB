# Instructions for AI coding agents

This file is for AI coding agents (and the people running them) working on a
clone or fork of glmmTMB. The full contribution guidelines are in
[`.github/CONTRIBUTING.md`](.github/CONTRIBUTING.md); the points below are the
ones that matter most for automated or LLM-assisted work.

## Before opening an issue or pull request

- **Do not open issues or pull requests on the upstream repository
  (`glmmTMB/glmmTMB`) without explicit approval from the human you are working
  for**, who must have reviewed the content.
- **No bulk submissions.** Do not open multiple issues or PRs as part of an
  automated sweep. Collect the problems in a single issue and wait for a
  maintainer's response before opening any PR.
- **Open an issue before a PR** for anything beyond a trivial fix, and wait
  for the maintainers to agree that the change is wanted.
- **Disclose LLM assistance** in every issue, PR, and comment you draft, and
  say whether the problem was encountered in real use or found by code review.

## Writing issues and PRs

- Keep descriptions short and plain: the problem, a minimal reproducible
  example, the fix, and the tests that were run. Human maintainers read every
  word; long, exhaustive write-ups make review harder, not easier.
- One problem per PR.
- Don't claim tests pass unless you ran them; report the command and result.

## Code changes

- The R package is in the `glmmTMB/` subdirectory; the C++ (TMB) template is
  `glmmTMB/src/glmmTMB.cpp`.
- Documentation and `NAMESPACE` are generated with roxygen2: edit the
  comments in `glmmTMB/R/` and regenerate (`make doc-update` and
  `make namespace-update` from the repository root); don't edit
  `glmmTMB/man/*.Rd` or `glmmTMB/NAMESPACE` by hand.
- Add a NEWS entry to `glmmTMB/inst/NEWS.Rd` and regression tests under
  `glmmTMB/tests/testthat/`. Gate tests that take more than a few seconds
  behind `skip_on_cran()`.
- Any user-visible change, including a bug fix, breaks backward compatibility
  and may break downstream packages. Flag such changes explicitly in the PR
  description.
- Keep changes minimal and focused; don't reformat or refactor unrelated
  code.
