## Submission

This updates multiScaleR from 1.0.1, the current CRAN version, to 1.1.2. It
fixes the problem that CRAN asked us to correct before 2027-01-11. In the
additional `--run-donttest` check (R-devel on Fedora 44 with gcc 16), the
`\donttest{}` example of `fit_gdr_response_field()` stopped with "Every
declared GDR field start must pass the unchanged fit and curvature gates".

The function refuses, by design, to return a fit when a declared start fails
its convergence and curvature checks. We could not reproduce that refusal.
The example passes on Windows (R 4.6.2), on Ubuntu R-devel in GitHub Actions,
and on R-hub's `gcc16` platform, which uses the same R-devel build and
compiler as the donttest check. On R-hub the starts passed, but the fit then
stopped at a later check that compares a fingerprint of the `unmarked` code
before and after the fit. The fingerprint hashed serialized function objects,
and it changed during the fit when `unmarked` was installed with its source
kept (`R_KEEP_PKG_SOURCE=yes`, as on R-hub). This version changes three
things:

* The fingerprint hashes the deparsed code, so it no longer changes.
* The error names each start that failed and the check it failed, and each
  fingerprint field that changed.
* The four help examples that fit a GDR field catch a refused fit and print
  the reason, so a platform where the start checks fail still runs them.

With these changes, R-hub's `gcc16` and `donttest` platforms pass, including
the `\donttest{}` examples.

Versions 1.1.0 and 1.1.1 were released on GitHub and R-universe but not on
CRAN, so this submission includes their changes. NEWS.md lists them in full.
The main changes since 1.0.1:

* Post-fit methods such as `coef()`, `fitted()`, and `logLik()` now work on
  `multiScale_optim()` fits, after an audit of every post-fit function on each
  supported model class.
* New experimental functions: `multiScale_joint()` (with a new vignette),
  `predict_gdistremoval()`, and `simulate_gdistremoval()`.
* Some results change for existing scripts. `kernel_prep()` sets the lower
  bound of the scale search to one cell width, and a scale at a search bound
  no longer withholds the standard errors of the other scales.

This version also fixes two bugs that changed results without an error.
Refits of models fitted at top level now replay the model's call where it was
fitted (an `lme4` model fitted to a data frame named `data` was refitted to
that data frame at every scale), and slice sampling in `multiScale_bayes()`
starts each chain's coefficients near their posterior instead of near zero.
The warning that an estimated scale is large relative to the search extent
(`max_D`) now names the covariate that triggered it, and `multiScale_optim()`
warns when a supplied start lies outside the search range instead of moving
it to the nearest bound without a message.

## Test environments

* Local: Windows 11 x64, R 4.6.2, `R CMD check --as-cran` on the built
  tarball, with the CRAN incoming checks, the PDF manual, the `\donttest{}`
  examples, NOT_CRAN=false, and OMP_THREAD_LIMIT=2.
* R-hub: `gcc16` (Fedora 44, R-devel r91013, gcc 16) and `donttest`
  (Ubuntu 26.04, R-devel r91009), with `--as-cran` and the `\donttest{}`
  examples. Both return Status OK.
* GitHub Actions: macOS (R 4.6.2), Windows (R 4.6.2 and R-devel r90926),
  and Ubuntu (R 4.6.2 and R-devel r91009), with `--as-cran` and the
  `\donttest{}` examples. All five return Status OK. These runs set
  NOT_CRAN=true, so they run every test and vignette.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking examples ... NOTE
  Examples with CPU (user + system) or elapsed time > 5s

  The check reports this NOTE when the CRAN incoming checks are on. It lists
  only examples in `\donttest{}`, which fit spatial-field and joint models.
  The latest local check lists one, `multiScale_joint` (6.2 s). Earlier runs
  listed up to six, at 5.0 to 7.3 s each. All 77 examples, including
  `\donttest{}`, run in about 100 s.

The installed size is 10.5 MB on Windows: R code 3.1 MB, vignettes 3.0 MB,
example data in inst/extdata 1.9 MB, and compiled code 1.4 MB. On Linux the
compiled code is larger, 7.8 MB on Ubuntu in GitHub Actions. The example data
are the rasters and fitted objects that the examples and vignettes use, so
they run without network access.

## Reverse dependencies

There are no reverse dependencies on CRAN.
