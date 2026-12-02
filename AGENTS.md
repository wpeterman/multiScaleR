# AGENTS.md

## Purpose
This repository contains an R package. The goal of any automated coding work is to make targeted, reviewable improvements while preserving package stability, documentation integrity, and reproducibility.

## General rules
- Prefer small, minimal diffs.
- Do not make broad refactors unless explicitly requested.
- Preserve existing public function interfaces unless the task explicitly requires changing them.
- Do not guess about intended statistical or scientific behavior. Flag uncertainty clearly.
- Do not silently change numerical behavior, defaults, or return values.
- When touching package code, also inspect tests, documentation, and examples that may need updating.


## Package structure
Typical files and directories that may be relevant:
- `DESCRIPTION`
- `NAMESPACE`
- `R/`
- `man/`
- `tests/testthat/`
- `vignettes/`
- `src/` and `inst/` if present
- `.github/workflows/`

## Coding expectations
- Follow the existing code style in the repository.
- Keep functions focused and avoid unnecessary abstraction.
- Add moderate annotation to code and functions for future understanding
- Prefer readable base R unless the repository already uses tidyverse-style conventions in that part of the codebase.
- Avoid introducing new dependencies unless clearly justified.
- If a new dependency is necessary, explain why and update:
  - `DESCRIPTION`
  - namespace usage
  - any affected documentation/tests

## Documentation rules
- This package uses roxygen2 documentation unless the repository clearly indicates otherwise.
- If function behavior, arguments, defaults, return values, or examples change, update the roxygen comments in `R/`.
- Do not edit generated `.Rd` files directly unless explicitly instructed.
- Keep examples lightweight and CRAN-safe.
- Do not use em-dashes within sentences. Reserve use for headings, tables, bullet lists.
- Use American English.
- Do not create or fabricate references in support of methods.

## Vignette rules
- Be as descriptive in text as possible to make the document educational.
- Provide annotation of code.
- Do not use em-dashes within sentences. Reserve use for headings, tables, bullet lists.
- Use American English.
- Do not create or fabricate references in support of methods.

## Testing rules
- For any nontrivial code change, add or update tests in `tests/testthat/`.
- Prefer focused tests that verify behavior, edge cases, and regressions.
- Do not remove failing tests merely to make checks pass unless explicitly instructed and justified.
- If behavior changes intentionally, update tests to reflect the new contract and note that clearly.

## Versioning rules
The package follows semantic versioning with a development suffix.

- Released versions have three components, `MAJOR.MINOR.PATCH`, and exist only on `master`. Each release is tagged `vMAJOR.MINOR.PATCH`.
  - MAJOR: existing user code gives a different result or stops running (removed or renamed arguments, changed defaults, changed return values, changed numerical or reporting behavior).
  - MINOR: new functionality that leaves existing user code unaffected.
  - PATCH: bug fixes and documentation changes only.
- Development versions have four components, `MAJOR.MINOR.PATCH.9000` and up, and are used on every branch other than `master`. The first three components are the most recent release.
- A feature, research, or fix branch keeps the version of the `dev` commit it started from. Increase the fourth component by 1 once, when the branch lands on `dev` (for example `1.0.0.9000` to `1.0.0.9001`), and update `DESCRIPTION` to match.
- Do not change the first three components unless a release is explicitly requested. The size of the release increment is decided at release time from the accumulated changes, not per commit.
- From 1.0.0 onward, a breaking change to an exported function requires either a deprecation cycle (warn for one MINOR release, then remove) or a MAJOR release. Functions documented as experimental are exempt.

## Updating rules
- Provide a succinct, minimal review of what the update contains.
- Record user-facing changes in `NEWS.md` as brief bullets of one to three lines.
  - Add bullets to a single `multiScaleR (development version)` section at the top of the file. Do not create a section per development version.
- Do not commit changes until explicitly asked. Minor related edits can accumulate into one commit.

## Release rules
Carry out a release only when explicitly requested.

- Set the version in `DESCRIPTION` to the three-component release number.
- Rename the `multiScaleR (development version)` news section to the release number.
- After the release commit is on `master`, tag it `vMAJOR.MINOR.PATCH`. Do not push tags or create a GitHub release without explicit approval.
- Immediately after the release, set development branches to `MAJOR.MINOR.PATCH.9000` and start a new development section in the news file.

## Branches and the value gate
- Start every new feature, experimental function, or evidence study on its own branch from `dev` (`feature/<name>`, or `research/<name>` for evidence-only work). It stays there until it passes the gate below and the maintainer explicitly approves the merge to `dev`.
- The gate:
  1. It changes what a user gets or does: a correct result, a faster fit, a capability users need, or a warning where a problem occurs.
  2. Evidence shows that it works and does better than what the package already offers.
  3. Its documentation is in proportion. A help page covers usage, arguments, the return value, and how to read the output, with any evidence in a sentence or two. Vignette text is limited to actionable guidance, about 400 words per feature at most. Simulation tables stay in `tools/validation/` or external reports.
  4. No new shipped cache is larger than about 50 KB, and the built tarball stays under 5 MB.
  5. Its NEWS entry is one bullet of three lines or fewer.
- Bug fixes and speedups with regression tests use short-lived branches and can merge to `dev` once checks pass and the maintainer approves.
- Work that does not pass the gate is parked on a `park/<name>` branch, recorded with the reason it was parked and the evidence that would justify a merge.

## Development workflow
- Work on one feature or fix at a time, ideally on a dedicated branch.
- Make code/doc/test changes first, then inspect `git status` and `git diff` before committing.
- Run `devtools::document()`, `devtools::test()`, and `devtools::check(args = "--no-manual")` before a final commit when feasible.
- If Pandoc is unavailable in the current shell, `devtools::check(args = "--no-manual", build_args = "--no-build-vignettes", document = FALSE)` can be used as a pre-check, but run one final vignette-enabled check in RStudio when vignette files changed.
- After validation, bump the development version once, make one concise commit for the batch of related changes, and merge to `master` only after that branch is stable.

## Validation expectations
After making changes, recommend the relevant validation commands. Common commands include:

```r
devtools::document()
devtools::test()
devtools::check()
```
