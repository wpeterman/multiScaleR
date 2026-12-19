## Submission

This updates multiScaleR from 1.0.1, the current CRAN version, to 1.2.1. It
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

Versions 1.1.0, 1.1.1, and 1.2.0 were released on GitHub and R-universe but
not on CRAN, so this submission includes their changes. NEWS.md lists them
in full. The main changes since 1.0.1:

* Post-fit methods such as `coef()`, `fitted()`, and `logLik()` now work on
  `multiScale_optim()` fits, after an audit of every post-fit function on each
  supported model class.
* New experimental functions: `multiScale_joint()` (with a new vignette),
  `predict_gdistremoval()`, `simulate_gdistremoval()`, `profile_predict()`,
  and `profile_sigma_pair()`.
* `kernel_prep()` and `kernel_scale.raster()` run several times faster with
  the same results, and multiScaleR no longer imports dplyr.
* Some results change for existing scripts. `kernel_prep()` sets the lower
  bound of the scale search to one cell width, a scale at a search bound no
  longer withholds the standard errors of the other scales, and
  `multiScale_optim()` starts smooth-kernel searches from the best point of a
  coarse grid, which finds the best fit more often.

This version also fixes two bugs that changed results without an error.
Refits of models fitted at top level now replay the model's call where it was
fitted (an `lme4` model fitted to a data frame named `data` was refitted to
that data frame at every scale), and slice sampling in `multiScale_bayes()`
starts each chain's coefficients near their posterior instead of near zero.
The warning that an estimated scale is large relative to the search extent
(`max_D`) now names the covariate that triggered it, and `multiScale_optim()`
warns when a supplied start lies outside the search range instead of moving
it to the nearest bound without a message.

Version 1.2.1 fixes four problems found in an applied analysis with the
`profile_glm` backend. `kernel_scale.raster(clamp = TRUE)` clamped
`profile_glm` and `joint_nb2` fits to the covariate range at the starting
scale instead of the fitted scale. Spatial `cross_validate()` failed negative
binomial folds when `MASS::glm.nb()` warned about theta in the starting fit,
which only seeds the scale search. The `cross_validate()` functions now accept
a fitted model as `kernel_inputs`, and internal trial fits no longer leak
`glm.fit` convergence warnings.

## Test environments

* Local: Windows 11 x64, R 4.6.2, `R CMD check --as-cran` on the built
  tarball, with the CRAN incoming checks, the PDF manual, the `\donttest{}`
  examples, NOT_CRAN=false, and OMP_THREAD_LIMIT=2.
* R-hub: `gcc16` (Fedora 44, R-devel 2026-12-17 r91109, gcc 16) and
  `donttest`, both with the `\donttest{}` examples.
* GitHub Actions: Windows (R release and R-devel), macOS (R release), and
  Ubuntu (R release and R-devel).

## R CMD check results

0 errors | 0 warnings | 0 notes on R-hub and GitHub Actions.

The local check reported one NOTE:

* checking examples ... NOTE
  Examples with CPU (user + system) or elapsed time > 5s

  The check reports this NOTE when the CRAN incoming checks are on. It lists
  eight examples, each with a `\donttest{}` section, which this check runs.
  The longest is `multiScale_joint` (21.0 s), which fits two data sets and
  profiles their shared scales. The others took 5.2 s to 9.8 s. Since 1.1.0
  the profile checks a wider range so that its limits bound the region around
  the estimate, which takes longer. Timings on this laptop vary with its load:
  the same `multiScale_joint` example took 15 s to 27 s in repeated runs. On
  R-hub's `gcc16` platform the examples ran in 61 s, and in 120 s with the
  `\donttest{}` examples, without this NOTE.

The installed size is 11.0 MB on Windows: R code 3.3 MB, vignettes 3.1 MB,
example data in inst/extdata 1.9 MB, compiled code 1.5 MB, and help 1.1 MB.
The example data are the rasters and fitted objects that the examples and
vignettes use, so they run without network access.

## Reverse dependencies

There are no reverse dependencies on CRAN.
