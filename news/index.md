# Changelog

## multiScaleR 1.2.1

- `kernel_scale.raster(clamp = TRUE)` on `profile_glm` and `joint_nb2`
  fits clamps to the covariate range at the fitted scales, not at the
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  starting sigma, as do
  [`profile_predict()`](https://wpeterman.github.io/multiScaleR/reference/profile_predict.md)
  and
  [`plot_marginal_effects()`](https://wpeterman.github.io/multiScaleR/reference/plot_marginal_effects.md)
  curves.

- [`cross_validate()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate.md)
  no longer fails spatial NB2 folds when
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) warns
  about theta in the starting fit, which only seeds the scale search. A
  failed training-model check now names the condition that failed.

- [`cross_validate()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate.md),
  [`cross_validate_mixed()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_mixed.md),
  [`cross_validate_field()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_field.md),
  and
  [`cross_validate_clogit()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_clogit.md)
  accept a fitted model as `kernel_inputs`. Passing `fit$kernel_inputs`,
  which lacks `min_D` and `max_D`, gives an error naming this.

- Analytic-backend trial fits no longer leak
  `glm.fit: algorithm did not converge` warnings from starts that are
  later refined or discarded.

## multiScaleR 1.2.0

- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  now starts smooth-kernel refit searches from the best point of a
  coarse grid of sigma values (`start_strategy = "grid"`). In
  simulations, missed optima fell from 5.4% to 0.9% of fits.

- The grid-start refit search restarts once from its solution when
  L-BFGS-B stops with a line-search error (code 51 or 52), as
  [`multiScale_joint()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_joint.md)
  does, and reports convergence when the restart cannot lower the
  objective.

- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  now flags a search that returns its start because refits next to it
  failed (`start_stall` reason `"refit_failed_near_start"`), for
  supplied `par` too; such fits no longer say “The estimates stand”.

- A screened or grid start that stays on a search bound, because the
  best fit lies there, is no longer reported as a stalled search.

- The `max_D` warning names each covariate that triggered it and the
  distance compared with `max_D`, in
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html),
  and verbose
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  output, and explains the check. The covariate names had been dropped,
  so `diagnostics(fit)$max_distance$variables` was empty.

- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  warns when a supplied `par` lies outside the refit search range. Such
  a start, for example a sigma in map units instead of sigma / `max_D`,
  was silently moved to the nearest bound.

- [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  of joint Laplace and uncorrected marginal Laplace fits marks group SDs
  and the NB2 size as exploratory (`group_sd_caution`,
  `dispersion_caution`). Their intervals rarely held the true values.

- `multiScale_bayes(method = "laplace")` warns when a scale formula has
  a random intercept, because joint Laplace overstated between-group
  scale SDs.

- Scale group labels show numeric covariates to three significant
  digits, as in `trait=-0.671, species=sp01`.

- New experimental
  [`profile_predict()`](https://wpeterman.github.io/multiScaleR/reference/profile_predict.md)
  gives confidence limits for predictions, at points or across a raster,
  that include uncertainty in the kernel scales.

- [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)
  gains `method = "profile"`, which refits the other scales at each
  value, plus `refine` and `level`. On the analytic backends it returns
  an exact `slope`, which
  [`plot()`](https://rspatial.github.io/terra/reference/plot.html) uses
  to draw a smooth curve.

- New experimental
  [`profile_sigma_pair()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma_pair.md)
  maps the joint region of two scales, such as two copies of one
  landscape layer.

- [`simulate_bayes_prior()`](https://wpeterman.github.io/multiScaleR/reference/simulate_bayes_prior.md)
  gains `return_parameters`, which keeps the parameter values behind
  each simulated data set for calibration checks.

- [`cross_validate()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate.md)
  and
  [`cross_validate_glm()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_glm.md)
  can score Gaussian fits with `metrics = "neg_log_score"`.

- Every cross-validation function accepts lean inputs prepared with the
  new `kernel_prep(bin_domain = "envelope")`, with the same results as
  inputs that keep their cells.

- `summary(fit, profile = TRUE)` reports an `NA` limit labeled
  `"profile-unresolved"` instead of a limit next to a failed refit, and
  a failed
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)
  slice value is `NA`.

- [`multiScale_joint()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_joint.md)
  profile limits bound the region around the estimate, and a new
  `disconnected` column flags a second supported region.

- Parallel searches, profiles, and raster predictions send each worker
  one copy of the data it needs (70 MB instead of 210 MB in one test),
  and stop with an error when a worker cannot refit the model.

- Lean
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  (`store_cell_data = FALSE`) bins cells as it reads the raster: 1,000
  points took 6 s instead of 79 s and 1.3 GB instead of 5.9 GB in one
  test, with identical bins.

- [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  and
  [`kernel_prep_by_group()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep_by_group.md)
  also read the raster grid directly when they keep the cell data: 1,000
  points took 1.9 s instead of 9.8 s in one test. The returned objects
  match, apart from last-digit rounding in the starting covariates on
  some platforms.

- multiScaleR no longer depends on dplyr, which only unreachable code in
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  used.

- [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  maps Gaussian kernel means with
  [`terra::focal()`](https://rspatial.github.io/terra/reference/focal.html),
  8 to 22 times faster, and its FFT is faster for other kernels and
  metrics. Values agree to rounding error.

- Profile limits reuse repeated refits and start from nearby solutions,
  with identical limits and up to about 80% fewer likelihood
  evaluations.

- [`plot.multiScaleR()`](https://wpeterman.github.io/multiScaleR/reference/plot.multiScaleR.md)
  draws its interval band once instead of 200 times.

- [`vignette("v09-estimates-and-intervals")`](https://wpeterman.github.io/multiScaleR/articles/v09-estimates-and-intervals.md)
  shows profiles for correlated layers and how to test two scales for
  one layer.

- [`vignette("v11-spatial-fields")`](https://wpeterman.github.io/multiScaleR/articles/v11-spatial-fields.md)
  reports how often field-fit intervals held the truth, and that a field
  does not protect a broad-scale kernel coefficient from an unmeasured
  driver.

- [`vignette("v13-bayesian-scales")`](https://wpeterman.github.io/multiScaleR/articles/v13-bayesian-scales.md)
  adds experimental community models with a trait trend in species’
  scales, and
  [`vignette("v15-bayesian-computation")`](https://wpeterman.github.io/multiScaleR/articles/v15-bayesian-computation.md)
  reports simulation-based calibration of each method.

- [`?cross_validate`](https://wpeterman.github.io/multiScaleR/reference/cross_validate.md)
  notes that held-out scores rank kernel families at about chance.
  [`?"multiScaleR-kernels"`](https://wpeterman.github.io/multiScaleR/reference/multiScaleR-kernels.md)
  explains ring weights and a sigma that follows `max_D`.
  [`?multiScale_optim`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  advises spare processors for `glmmTMB`.

## multiScaleR 1.1.1

- [`fit_gdr_response_field()`](https://wpeterman.github.io/multiScaleR/reference/fit_gdr_response_field.md)
  no longer stops with “provider … changed” when unmarked keeps its
  source (as with `R_KEEP_PKG_SOURCE=yes`): the fingerprint of
  [`unmarked::gdistremoval()`](https://ecoverseR.github.io/unmarked/reference/gdistremoval.html)
  now hashes its deparsed code.

- [`fit_gdr_response_field()`](https://wpeterman.github.io/multiScaleR/reference/fit_gdr_response_field.md)
  errors now say what failed: each declared start that failed its gates,
  with the gate, and each provider fingerprint field that changed during
  the fit.

- The four GDR field help examples print why a fit was refused instead
  of stopping, so a platform where the start checks refuse the fit still
  runs them.

- The default refit replays the model’s call where the model was fitted.
  Refits of top-level `lme4` models could silently use a data frame
  named `data`, and calls naming `q`, `gamma`, or a helper’s `formula`
  failed.

- [`multiScale_joint()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_joint.md)
  builds the offset models of shared coefficients the same way, so
  models fitted inside functions no longer stop the joint fit.

- Slice sampling in
  [`multiScale_bayes()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_bayes.md)
  starts each chain’s coefficients from their Gaussian approximation
  instead of near zero, which had left Poisson chains stuck. Slice draws
  for non-Gaussian responses change.

## multiScaleR 1.1.0

- Fixes from an integration audit that ran every post-fit function on
  real fits of each supported model class and backend. A new test,
  `test-integration-matrix.R`, now repeats that check: each combination
  of model and post-fit function must either work or refuse with a
  documented message.

- [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`family()`](https://rdrr.io/r/stats/family.html),
  [`deviance()`](https://rdrr.io/r/stats/deviance.html), and
  [`df.residual()`](https://rdrr.io/r/stats/df.residual.html) now work
  on
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  fits and read the model refitted at the estimated scales.
  `fitted(fit)` used to return the starting model, and the others
  returned `NULL` or failed.
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`AIC()`](https://rdrr.io/r/stats/AIC.html), and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) now work too and count
  each estimated scale and shape parameter, so they match
  `aic_tab(AICc = FALSE)` and
  [`bic_tab()`](https://wpeterman.github.io/multiScaleR/reference/bic_tab.md).
  On a
  [`multiScale_bayes()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_bayes.md)
  fit, [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html), and
  [`diagnostics()`](https://wpeterman.github.io/multiScaleR/reference/diagnostics.md)
  now stop with a pointer to the Bayesian tools, and
  [`nobs()`](https://rdrr.io/r/stats/nobs.html) returns the number of
  observations.

- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  now completes for
  [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) models, which
  failed after the search with “Expecting a single value”. Wald scale
  limits use N minus the number of fixed coefficients as residual
  degrees of freedom.
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  and [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  now work for
  [`amt::fit_clogit()`](https://rdrr.io/pkg/amt/man/fit_clogit.html) and
  [`amt::fit_issf()`](https://rdrr.io/pkg/amt/man/fit_clogit.html) fits
  made with the default `refit` backend.

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  now explain every scale reported without a standard error:
  `conditional_logit` fits point to
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md),
  `profile_glm` and `joint_nb2` fits name the withheld scales and the
  reasons under the scale table, and fits whose Hessian included a
  failed refit or could not be inverted now say so. Fits made through
  [`do.call()`](https://rdrr.io/r/base/do.call.html) print a compact
  call instead of appearing to hang. `summary(fit, profile = TRUE)` on a
  fit with a declared `radius_grid` now warns and returns the summary
  instead of stopping. Printing the summary of a `profile_glm` negative
  binomial fit at the Poisson limit no longer fails inside `MASS` on the
  undefined theta standard error.

- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  now refits models fitted inside a function or
  [`lapply()`](https://rdrr.io/r/base/lapply.html) with the formula in a
  local variable, such as a multi-species loop built with
  [`reformulate()`](https://rdrr.io/r/stats/delete.response.html). These
  fits used to fail after the whole search with “object ‘form’ not
  found”. When a workspace object had the same name as the local
  formula, the refit silently used the workspace object and could fit a
  different model. The model’s own formula environment is now used
  first.

- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  now checks once, before the search, that the model can be refitted. A
  fitting call that names an object that no longer exists, or a model
  whose raw inputs cannot be recovered (for example an
  [`amt::fit_issf()`](https://rdrr.io/pkg/amt/man/fit_clogit.html) fit
  with `cos(ta_)` in its formula, or a Cox or `amt` fit made without
  `model = TRUE`), now stops at once and says what to change.

- Refitted models keep any raw training inputs that post-fit tools
  cannot otherwise recover.
  [`plot_marginal_effects()`](https://wpeterman.github.io/multiScaleR/reference/plot_marginal_effects.md),
  [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md),
  and raster
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  now work for [`nlme::gls()`](https://rdrr.io/pkg/nlme/man/gls.html)
  fits, for [`clogit()`](https://rdrr.io/pkg/survival/man/clogit.html)
  and [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) fits made
  without `model = TRUE`, and for step-selection formulas with
  `cos(ta_)` or similar terms on both the `refit` and
  `conditional_logit` backends.

- A covariate used in both parts of a
  [`pscl::zeroinfl()`](https://rdrr.io/pkg/pscl/man/zeroinfl.html) or
  [`pscl::hurdle()`](https://rdrr.io/pkg/pscl/man/hurdle.html) model now
  gets one scale; these fits failed after the search. Cox models with
  [`cluster()`](https://rdrr.io/pkg/survival/man/cluster.html) terms now
  refit.

- `kernel_scale.raster(clamp = TRUE)` now works when a covariate enters
  the model only through a function such as
  [`poly()`](https://rdrr.io/r/stats/poly.html),
  [`splines::ns()`](https://rdrr.io/r/splines/ns.html), or
  [`log()`](https://rdrr.io/r/base/Log.html), and `include_fixed = TRUE`
  now works for a fixed-radius metric used inside
  [`poly()`](https://rdrr.io/r/stats/poly.html) or
  [`log()`](https://rdrr.io/r/base/Log.html).

- A model fitted with the `offset =` argument (rather than
  [`offset()`](https://rdrr.io/r/stats/offset.html) in the formula) no
  longer gets predictions that reuse its training offsets.
  [`plot_marginal_effects()`](https://wpeterman.github.io/multiScaleR/reference/plot_marginal_effects.md)
  holds the offset at its mean,
  [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  adds an offset layer, and an offset that is not a data column gives a
  clear error.

- [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  now warns when the default value 0 of a nonspatial covariate makes a
  formula term undefined, such as `log(sl_)`, which made every cell of
  the map 0 or infinite. Supply a value with `site_values`.

- [`plot_marginal_effects()`](https://wpeterman.github.io/multiScaleR/reference/plot_marginal_effects.md)
  now draws
  [`colext()`](https://ecoverseR.github.io/unmarked/reference/colext.html)
  fits (state component `psi`), accepts `type = "state"` for
  [`gdistsamp()`](https://ecoverseR.github.io/unmarked/reference/gdistsamp.html)
  and
  [`gmultmix()`](https://ecoverseR.github.io/unmarked/reference/gmultmix.html)
  fits, warns instead of silently returning an empty list when the
  requested component has no covariates, and refuses penalized Cox
  ([`frailty()`](https://rdrr.io/pkg/survival/man/frailty.html)) fits
  with a clear message.

- Cross-validation:
  [`cross_validate()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate.md),
  [`cross_validate_glm()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_glm.md),
  [`cross_validate_clogit()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_clogit.md),
  [`cross_validate_mixed()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_mixed.md),
  [`cross_validate_field()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_field.md),
  and
  [`cross_validate_bayes()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_bayes.md)
  now warn when they return a result with unscored folds, giving the
  number of failed folds and the first reasons recorded in `errors`.
  [`cross_validate()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate.md)
  with the `profile_glm` or `joint_nb2` backend now stops before fitting
  any fold when the formula has an estimated hard radius, a weighted
  surface metric other than SQ, or a fixed kernel, and
  [`cross_validate_clogit()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_clogit.md)
  with `conditional_logit` stops before fitting when the kernel is not
  Gaussian or exponential or a predictor is a hard radius.
  [`cross_validate()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate.md),
  [`cross_validate_glm()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_glm.md),
  and
  [`cross_validate_clogit()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_clogit.md)
  now accept a tibble, such as
  [`amt::random_steps()`](https://rdrr.io/pkg/amt/man/random_steps.html)
  output. A fold stopped by an estimated hard radius now suggests
  `optim_args = list(radius_grid = ...)`.
  [`cv_tab()`](https://wpeterman.github.io/multiScaleR/reference/cv_tab.md)
  and
  [`select_cv()`](https://wpeterman.github.io/multiScaleR/reference/select_cv.md)
  now say when they receive one CV result or a fitted model instead of a
  named list, and
  [`cross_validate_bayes()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_bayes.md)
  names `bin_reference = "fixed"` when it refuses inputs prepared with
  `store_cell_data = FALSE`.

- Bayesian fits: parallel
  [`multiScale_bayes()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_bayes.md)
  fits on Windows now retry briefly when a worker file cannot be removed
  at once, instead of stopping with “Cannot clear Bayesian worker data”.
  [`diagnose_bayes_scales()`](https://wpeterman.github.io/multiScaleR/reference/diagnose_bayes_scales.md)
  and
  [`diagnose_bayes_probabilities()`](https://wpeterman.github.io/multiScaleR/reference/diagnose_bayes_probabilities.md)
  now report that a `method = "prepare"` object has no posterior draws.
  [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md),
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md),
  [`prepare_prediction()`](https://wpeterman.github.io/multiScaleR/reference/prepare_prediction.md),
  and
  [`scale_inference()`](https://wpeterman.github.io/multiScaleR/reference/scale_inference.md)
  now point a Bayesian fit to
  [`posterior_scales()`](https://wpeterman.github.io/multiScaleR/reference/posterior_scales.md),
  [`predict_scales()`](https://wpeterman.github.io/multiScaleR/reference/predict_scales.md),
  and
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html).

- `backend = "conditional_logit"` now accepts
  [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) responses
  such as `Surv(rep(1, nrow(dat)), case)` and `Surv(one, case)`, not
  only a literal row count.

- Clearer messages: `kernel_scale.raster(match_buffer = TRUE)` names the
  failed requirement (missing CRS, longitude/latitude, or resolution)
  and shows how to assign a CRS; `kernel_scale.raster(fft = FALSE)`
  explains a kernel window larger than twice the raster and suggests
  `fft = TRUE`;
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  suggests `sigma =` when an estimated metric is constant at its
  starting scale;
  [`aic_tab()`](https://wpeterman.github.io/multiScaleR/reference/aic_tab.md)
  and
  [`bic_tab()`](https://wpeterman.github.io/multiScaleR/reference/bic_tab.md)
  name an empty list, a bare fit, or NULL elements; and refusals from
  `joint_mixed`, `joint_nb2`,
  [`scale_inference()`](https://wpeterman.github.io/multiScaleR/reference/scale_inference.md),
  [`response_field_geometry()`](https://wpeterman.github.io/multiScaleR/reference/response_field_geometry.md),
  and prediction of `pscl` and `unmarked` fits without a valid `type` or
  `component` name the failed condition and the valid values.

- [`sim_dat_unmarked()`](https://wpeterman.github.io/multiScaleR/reference/sim_dat_unmarked.md)
  points now carry the raster’s CRS, so
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  no longer warns about a missing CRS. Simulated values are unchanged.

- [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  now sets `min_D`, the lower bound of the sigma search in
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md),
  to one cell width, as
  [`kernel_prep_by_group()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep_by_group.md)
  already did. It used to take the distance between the first two cells
  extracted around the first point. When the top row of that buffer held
  a single cell, the second cell lay on the next row and `min_D` became
  several cells wide (for example 41 m with 10 m cells), so a fit could
  stop at a spurious lower bound with its standard error withheld.
  Inputs whose first two cells were neighbors in one row are unchanged.

- New experimental
  [`multiScale_joint()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_joint.md)
  estimates scales of effect jointly across two or more independent data
  sets. Each data set is first fitted with the default refit backend of
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md),
  so the data sets can use different model classes, for example Poisson
  counts and an `unmarked` occupancy model. A scale can be common to all
  data sets, separate for each, or common but seen through each data
  set’s sampling footprint
  ([`footprint_sd()`](https://wpeterman.github.io/multiScaleR/reference/footprint_sd.md)),
  and a landscape coefficient can be shared across data sets. Sites that
  data sets share can be named through `cluster` to report residual
  correlation and jackknife standard errors. The result gives
  profile-likelihood intervals, a likelihood-ratio test against separate
  scales, [`logLik()`](https://rdrr.io/r/stats/logLik.html) for
  [`AIC()`](https://rdrr.io/r/stats/AIC.html), and one `multiScaleR` fit
  per data set for plots, marginal effects, and maps.

- New vignette,
  [`vignette("v16-joint-data-sets", package = "multiScaleR")`](https://wpeterman.github.io/multiScaleR/articles/v16-joint-data-sets.md),
  works through
  [`multiScale_joint()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_joint.md)
  with three simulated surveys: a common scale and its test, surveys
  that share sites, a shared coefficient, and acoustic recorders with a
  sampling footprint.

- `multiScale_joint(scales = "footprint_scaled")` no longer stops at its
  starting values when a trial step would carry a data set’s apparent
  scale past its `max_D`, and it now also starts `kappa` at 0, so it no
  longer ends below the common-scale fit that it nests.
  [`anova()`](https://rdrr.io/r/stats/anova.html) of a common-scale fit
  against a `"footprint_scaled"` fit now treats `kappa = 0` as a
  boundary value, and the printed test against separate scales is no
  longer halved. Component fits in `$fits` now give follow-up advice at
  the joint scales.

- New experimental
  [`predict_gdistremoval()`](https://wpeterman.github.io/multiScaleR/reference/predict_gdistremoval.md)
  and
  [`simulate_gdistremoval()`](https://wpeterman.github.io/multiScaleR/reference/simulate_gdistremoval.md)
  for
  [`unmarked::gdistremoval()`](https://ecoverseR.github.io/unmarked/reference/gdistremoval.html)
  models, alone or inside a `multiScaleR` fit.
  [`predict_gdistremoval()`](https://wpeterman.github.io/multiScaleR/reference/predict_gdistremoval.md)
  combines the fitted components into whole-survey detection, abundance
  and density (including structural zeros for zero-inflated models), and
  the expected count, for the fitted surveys or for a new frame or
  survey protocol.
  [`simulate_gdistremoval()`](https://wpeterman.github.io/multiScaleR/reference/simulate_gdistremoval.md)
  draws new paired distance and removal histories. Both give each visit
  its own distance scale and use closed-form distance integrals for
  half-normal and exponential keys. In `unmarked` 1.5.2,
  [`getP()`](https://ecoverseR.github.io/unmarked/reference/getP.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html), and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) apply the first
  visit’s distance scale to every visit, and
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) back-transforms
  the zero-inflation parameter with
  [`exp()`](https://rdrr.io/r/base/Log.html). The distance-removal
  vignette shows both functions.

- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  fits of `unmarked` models are faster. Objective refits during the
  scale search now pass `se = FALSE` when the fitting function accepts
  it, which skips the coefficient Hessian that `unmarked` computes after
  its optimizer converges. Estimates and log-likelihoods are unchanged,
  and the final model keeps its original `se` setting. The
  [`pcount()`](https://ecoverseR.github.io/unmarked/reference/pcount.html)
  example in the user guide and the
  [`gdistremoval()`](https://ecoverseR.github.io/unmarked/reference/gdistremoval.html)
  example in the distance-removal vignette now fit about 30% faster,
  with identical results. A custom `refit_fn` is unaffected.

- `summary(fit, profile = TRUE)` on a `conditional_logit` fit now warns
  and returns the ordinary summary with scale limits as `NA`, instead of
  stopping. Printed summaries of `conditional_logit` fits with a
  hard-radius covariate now point to
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)
  rather than to `summary(x, profile = TRUE)`.

- [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  now adds the
  [`strata()`](https://rdrr.io/pkg/survival/man/strata.html) choice-set
  ID of a `conditional_logit` fit as a constant layer holding a fitted
  ID. As a result,
  [`terra::predict()`](https://rspatial.github.io/terra/reference/predict.html)
  on the native model maps relative selection scores without `const` and
  without a warning about a categorical covariate. `site_values` can
  select any other fitted ID.

- [`plot_marginal_effects()`](https://wpeterman.github.io/multiScaleR/reference/plot_marginal_effects.md)
  no longer fails with “factor strata(…) has new level” for
  `conditional_logit` fits that combine optimized predictors with a
  transformed fixed predictor, such as `scale(dist_to_road)`. Effect
  curves and
  [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  now take the choice-set ID from the fitted strata labels, so numeric
  IDs stay numeric and factor or character IDs keep every fitted level.

- The step-selection vignette shows how to map relative selection
  scores, including fits that started from
  [`amt::fit_clogit()`](https://rdrr.io/pkg/amt/man/fit_clogit.html).

- Scale standard errors are withheld one scale at a time. In 1.0.0 and
  1.0.1, one scale at a search bound removed the standard errors and
  Wald limits of every scale. Under the default `refit` backend this
  also affected older saved fits when printed. Now only the bounded
  scale loses them. The other scales report Wald standard errors that
  hold the bounded scale fixed at its bound, and
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  says so. `profile_glm` and `joint_nb2` fits now drop a scale’s
  standard error only when that scale fails a check: it sits at a bound,
  its log-scale SE exceeds one, or competing starts move it.

- `profile_glm` and `joint_nb2` joint uncertainty no longer stops at a
  scale on a search bound when the bound is the only failed check.
  `vcov(fit)` and `predict(fit, uncertainty = "joint")` now hold the
  bounded kernel parameters fixed at their bounds and let the other
  parameters vary. The bounded rows and columns of `vcov(fit)` are zero,
  and predictions name the held parameters in `conditional_on`.
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html),
  [`print()`](https://rdrr.io/r/base/print.html), and
  `diagnostics(fit)$profile_glm$joint_conditional_on` report them. These
  intervals are narrower than fully joint ones, so widen the search
  before relying on them. Fits with no bounded scale give the same
  results as before.

- `joint_mixed` fits now report a Wald standard error and log-scale Wald
  limits for each kernel scale, from the joint Hessian of the selected
  start. Before, every scale SE was `NA`. A scale loses its SE under the
  same per-scale checks as `profile_glm`, and every scale SE is withheld
  when the Hessian is not positive definite.
  `diagnostics(fit)$joint_mixed` gives the reason for each scale. In a
  simulation, 95% intervals held the true sigma in 77% to 97% of
  interior fits, so treat them with caution. Coefficient and prediction
  uncertainty still condition on the selected scales. `joint_mixed` fits
  also now warn when an estimate approaches `max_D` and fill `next_run`,
  as the analytic GLM backends do, and
  `diagnostics(fit)$joint_mixed$triggered` is `TRUE` only when a scale
  SE is withheld.

- `summary(fit, profile = TRUE)` and
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)
  now work for `joint_mixed` fits instead of stopping with “Scale
  profiling is not validated for joint_mixed”. Each profile point refits
  the native `glmmTMB` model with sigma held fixed, and with several
  scales the other scales are re-estimated as well. Limits follow the
  connected likelihood region around the estimate, and a limit at a
  search bound is labeled `"profile-bound-limited"`, as for
  `profile_glm` and `joint_nb2`. Every scale gets profile limits, even
  when its SE is withheld. In the same simulation, 95% profile intervals
  held the true sigma in 842 of 900 data sets (89% to 96% by scale and
  family), against 821 of 899 for Wald intervals.

- Kernel-weighted surface metrics (`surface_var(weighted = TRUE)` with
  `"sq"`, `"ssk"`, or `"sku"`) are now distance-binned when
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  uses `bin = TRUE`, the default, as kernel means are. Each cell’s
  centered value powers are split between the two nearest distance
  nodes, so the approximation stays as small as that of a binned kernel
  mean. In a 100-point example, refit searches ran in under a second
  instead of 53 to 91 seconds. Estimated scales and likelihoods change
  slightly from the exact per-cell values. Set `bin = FALSE` to keep the
  exact evaluation. Weighted `"sa"`, `kernel = "fixed"`, the analytic
  backends, and
  [`multiScale_bayes()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_bayes.md)
  still evaluate weighted surface metrics from every cell.

## multiScaleR 1.0.1

CRAN release: 2026-11-19

- Fits that check memory before automatic differentiation, including
  some
  [`multiScale_bayes()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_bayes.md)
  fits, no longer stop with “Cannot detect RAM” on Windows machines
  where PowerShell is slow or blocked. multiScaleR now reads total RAM
  directly from the operating system and runs outside commands only as a
  fallback.

- CRAN’s package check no longer runs the code in vignettes 2 to 15 or
  the 77 slowest test files, so the check fits within CRAN’s time limit.
  The built vignettes still show their full results, and GitHub Actions
  and `devtools::check()` still run every vignette and test.

## multiScaleR 1.0.0

multiScaleR 1.0.0 is the first release since 0.7.4. It adds Bayesian
scale estimation, new fitting backends, cross-validation that
re-estimates scales, and prediction tools, and it reorganizes the
documentation.

Some new tools are experimental, so their arguments and results may
change in a later release without a deprecation period:
[`multiScale_bayes()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_bayes.md),
[`scale_inference()`](https://wpeterman.github.io/multiScaleR/reference/scale_inference.md),
the `profile_glm` backend and the `radius_grid` argument of
[`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md),
predictions from the `joint_mixed` backend,
[`cross_validate_bayes()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_bayes.md),
[`cross_validate_mixed()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_mixed.md),
the count, binary, and positive families of
[`cross_validate_field()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_field.md),
and
[`diagnose_bayes_laplace()`](https://wpeterman.github.io/multiScaleR/reference/diagnose_bayes_laplace.md).
Their help pages say so.

### New tools

- [`multiScale_bayes()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_bayes.md)
  estimates scales of effect in a Bayesian model, with shared,
  covariate-dependent, and partially pooled scales. Slice sampling needs
  no Stan toolchain.
  [`posterior_scales()`](https://wpeterman.github.io/multiScaleR/reference/posterior_scales.md),
  [`predict_scales()`](https://wpeterman.github.io/multiScaleR/reference/predict_scales.md),
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html),
  and [`simulate()`](https://rdrr.io/r/stats/simulate.html) summarize
  and predict from a fit, and
  [`check_bayes_setup()`](https://wpeterman.github.io/multiScaleR/reference/check_bayes_setup.md),
  [`simulate_bayes_prior()`](https://wpeterman.github.io/multiScaleR/reference/simulate_bayes_prior.md),
  [`diagnose_bayes_scales()`](https://wpeterman.github.io/multiScaleR/reference/diagnose_bayes_scales.md),
  and
  [`diagnose_bayes_probabilities()`](https://wpeterman.github.io/multiScaleR/reference/diagnose_bayes_probabilities.md)
  check the setup, priors, and chains.
  [`diagnose_bayes_laplace()`](https://wpeterman.github.io/multiScaleR/reference/diagnose_bayes_laplace.md)
  checks a scale probability from a fast approximation.
- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  gains opt-in fitting backends: `profile_glm` and `joint_nb2` for GLM
  and negative binomial models, `joint_mixed` for glmmTMB
  random-intercept models, and `conditional_logit` for step-selection
  models fitted with
  [`survival::clogit()`](https://rdrr.io/pkg/survival/man/clogit.html)
  or `amt`. The default `refit` backend is unchanged.
- Cross-validation re-estimates the scales in every fold:
  [`cross_validate()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate.md),
  [`cross_validate_glm()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_glm.md),
  [`cross_validate_clogit()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_clogit.md),
  [`cross_validate_mixed()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_mixed.md),
  [`cross_validate_field()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_field.md),
  and
  [`cross_validate_bayes()`](https://wpeterman.github.io/multiScaleR/reference/cross_validate_bayes.md),
  with spatial and grouped folds from
  [`spatial_cv_folds()`](https://wpeterman.github.io/multiScaleR/reference/spatial_cv_folds.md)
  and
  [`grouped_cv_folds()`](https://wpeterman.github.io/multiScaleR/reference/grouped_cv_folds.md),
  and comparisons with
  [`cv_tab()`](https://wpeterman.github.io/multiScaleR/reference/cv_tab.md)
  and
  [`select_cv()`](https://wpeterman.github.io/multiScaleR/reference/select_cv.md).
- `multiScale_optim(radius_grid = )` compares listed radii for landscape
  and surface metrics with a hard radius.
- [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  works on fitted objects at survey points, new points, and rasters, and
  [`prepare_prediction()`](https://wpeterman.github.io/multiScaleR/reference/prepare_prediction.md)
  stores prediction snapshots. Prediction and effect plots cover more
  model classes, including GAM and BAM, Cox and `clogit`, spaMM, lme4,
  glmmTMB, and `unmarked` models with factors and repeated site-year
  rows.
- glmmTMB spatial response fields can be fitted with the default backend
  and mapped with
  [`response_field_geometry()`](https://wpeterman.github.io/multiScaleR/reference/response_field_geometry.md).
- Distance-removal (GDR) models from `unmarked` gain data checks and
  preparation
  ([`validate_unmarked_data()`](https://wpeterman.github.io/multiScaleR/reference/validate_unmarked_data.md),
  [`prepare_unmarked_data()`](https://wpeterman.github.io/multiScaleR/reference/prepare_unmarked_data.md),
  [`prepare_gdr_histories()`](https://wpeterman.github.io/multiScaleR/reference/prepare_gdr_histories.md),
  [`prepare_gdr_intervals()`](https://wpeterman.github.io/multiScaleR/reference/prepare_gdr_intervals.md),
  [`expand_gdr_intervals()`](https://wpeterman.github.io/multiScaleR/reference/expand_gdr_intervals.md)),
  simulation
  ([`sim_dat_gdr()`](https://wpeterman.github.io/multiScaleR/reference/sim_dat_gdr.md)),
  and a spatial abundance field
  ([`fit_gdr_response_field()`](https://wpeterman.github.io/multiScaleR/reference/fit_gdr_response_field.md),
  [`make_gdr_refitter()`](https://wpeterman.github.io/multiScaleR/reference/make_gdr_refitter.md),
  [`gdr_start_values()`](https://wpeterman.github.io/multiScaleR/reference/gdr_start_values.md)).
- [`scale_inference()`](https://wpeterman.github.io/multiScaleR/reference/scale_inference.md)
  examines the scale likelihood of single-kernel NB2 models, with
  optional bootstrap calibration.
- Landscape and surface metrics at a fixed radius can enter analytic and
  Bayesian models as fixed predictors. `covariate_transform = "raw"`
  keeps optimized covariates in their own units with the default
  backend.
- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  warns when the default refit search returns its starting values, names
  the remedy, and records `start_stall` in
  [`diagnostics()`](https://wpeterman.github.io/multiScaleR/reference/diagnostics.md).

### Changes that can affect existing scripts

- [`plot_marginal_effects()`](https://wpeterman.github.io/multiScaleR/reference/plot_marginal_effects.md)
  captions are off by default. Set `add_label = TRUE` to restore them.
- `pct_mx` clamping moves each limit by a share of the observed range,
  so projected values change when `pct_mx` is not 0.
- [`kernel_dist()`](https://wpeterman.github.io/multiScaleR/reference/kernel_dist.md)
  and
  [`plot_kernel()`](https://wpeterman.github.io/multiScaleR/reference/plot_kernel.md)
  take `shape` in place of `beta`. `beta` still works in this release,
  with a deprecation warning.
- [`library(multiScaleR)`](https://wpeterman.github.io/multiScaleR/) no
  longer attaches `sf`.
- Estimated fixed-kernel scales are reported as hard radii, without
  Hessian standard errors. Use `summary(fit, profile = TRUE)` for an
  interval.
- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  screens starting values by default for `kernel = "fixed"`, so
  fixed-kernel estimates can change. Set `start_strategy = "single"` to
  restore the old single start.
- CLUMPY follows the FRAGSTATS sign for dispersed classes, so it can be
  negative where it was positive.
- [`sim_rast()`](https://wpeterman.github.io/multiScaleR/reference/sim_rast.md)
  gives different layers for the same `user_seed`, because its fields
  are now simulated correctly.
- [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  averages over the mapped cells near raster edges with the default
  `fft = TRUE`, as
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  does at survey points. In 0.7.4, a raster with no missing cells was
  smoothed as if the area beyond its edge held zeros, which pulled
  values toward zero. Smoothed layers and projected maps change within
  the kernel’s reach of the edge.
- [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  with `fft = FALSE` keeps missing source cells missing instead of
  filling them. With `na.rm = FALSE`, windows that extend beyond the
  raster edge return `NA`.
- [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  under the analytic backends stops on arguments it cannot use.
- The vignettes have new names.

### Bug fixes

- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  withholds Wald standard errors, and warns, when a refit failed at one
  of the points used to compute the Hessian. The failure penalty had
  produced standard errors near zero with no warning.
- [`sim_dat()`](https://wpeterman.github.io/multiScaleR/reference/sim_dat.md)
  counts the points of an `sf` object correctly, sets `max_D` for the
  `"expow"` kernel from each layer’s sigma and shape, places points
  inside rasters whose extent does not start at the origin, and gives
  generated points the raster’s coordinate reference system.
- Parallel
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  runs stop their workers when worker setup fails or the run is
  interrupted, instead of leaving them running until R closes their
  connections.

### Documentation

- Fifteen vignettes in reading order: the quick start and user guide,
  then covariates and maps, fitting and evaluation, specialized models,
  and Bayesian estimation. They share one running example where the
  feature allows, and each explains how to read its output.
- Help pages organized into headed sections, new reference topics on
  kernels, fitting methods, predictions, and terms, pages describing
  each returned object, and runnable examples for every exported
  function.
- A package website, <https://wpeterman.github.io/multiScaleR/>, and a
  citation file. Binaries are available from R-universe,
  <https://wpeterman.r-universe.dev>.

## multiScaleR 0.7.4

- Marginal-effect plots for unmarked models recover predictor columns
  from component formulas, including factors and repeated site-year
  data. Numeric covariates are selected by name, categorical covariates
  retain their levels, and random effects are set to zero explicitly for
  conditional predictions.
- Parallel optimization now stops before screening or worker creation
  when the requested workers exceed the estimated RAM budget, with
  guidance for serial execution or eligible lean-mode inputs. RAM
  estimates include the binned summaries sent to workers. Unknown RAM
  estimates do not block execution.
- BREAKING REPORTING CHANGE:
  [`kernel_dist()`](https://wpeterman.github.io/multiScaleR/reference/kernel_dist.md),
  kernel plots, and the selected summary distance now default to the 2D
  radius containing the requested share of ideal untruncated planar
  kernel weight. Set `dimension = "1d"` to restore the original
  line-based definition. Fitted sigma values are unchanged.
- Summary `opt_dist` and `opt_distance` follow the selected dimension;
  use `opt_dist_1d` or `opt_dist_2d` for explicitly defined tables.
  Print methods show the selected definition first and retain the other
  for comparison.
- Kernel plots identify sigma, dimension, and radius or distance, and
  mark hard-radius covariates at their full buffer radius.
  Exponential-power 1D quantiles use the exact gamma formula, including
  long-tailed kernels.
- Simulation extents, projection windows, and stored optimization
  diagnostics retain their explicit 1D cutoff definitions.

## multiScaleR 0.7.3

- AIC, AICc, BIC, and sigma profiles count all free unmarked model
  parameters, including detection and variance components, using
  validated native metadata. Selection tables use explicit S4 likelihood
  dispatch; inconsistent metadata now raises an error instead of
  counting predictor names. AICc tables reject insufficient sample
  sizes, while profiles retain NA for undefined AICc.
- Clarify installation guidance and standardize terminology in help
  files and vignettes. Model-selection examples use bundled data with
  adequate sample size.

## multiScaleR 0.7.2

CRAN release: 2026-10-05

- `join_by` now preserves unmarked response and site-covariate row
  alignment, validates site keys, and rejects mismatched rows instead of
  recycling values.
- Optimization supports unmarked fits with component formula lists,
  including tested
  [`pcountOpen()`](https://ecoverseR.github.io/unmarked/reference/pcountOpen.html)
  and
  [`colext()`](https://ecoverseR.github.io/unmarked/reference/colext.html)
  workflows with static site covariates.
- Refit checks and sample-size diagnostics account for repeated and
  removed unmarked sites. Documentation and tests cover multi-year site
  mapping.

## multiScaleR 0.7.1

- [`kernel_prep_by_group()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep_by_group.md)
  prepares pooled model inputs from aligned annual or other
  group-specific rasters, with shared distance bins and pooled scaling.
- Adjacency metric projection now works on non-square rasters.
  Optimization rejects candidate scales that would change the fitted
  sample and reports when the starting model already excluded prepared
  observations.
- Hard-radius metrics display radius rather than sigma and omit invalid
  Hessian standard errors and Wald intervals; profile intervals remain
  available on request. Profiling reports refit failures instead of
  returning an all-penalty likelihood profile.
- Raster projection supplies input layers for model offsets and accepts
  scenario values through `offset_values`. Model selection includes
  ancillary likelihood parameters such as negative-binomial dispersion
  in its count.
- [`plot_marginal_effects()`](https://wpeterman.github.io/multiScaleR/reference/plot_marginal_effects.md)
  holds offset-only variables at their sample mean for prediction
  without drawing misleading effect panels for them.
- Preparation and optimization stop early with rename guidance when a
  raster layer, derived covariate, or model predictor is named `x`,
  which is reserved for internal coordinates.
- [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  extracts raster cells in batches of 25 points to reduce temporary
  extraction memory while preserving point order and results.
- [`kernel_dist()`](https://wpeterman.github.io/multiScaleR/reference/kernel_dist.md)
  gains `dimension = "2d"`, the radius of a circle holding `prob` of an
  ideal, untruncated planar kernel’s weight. For a Gaussian kernel at
  90%, it is about 2.15 sigma, versus 1.65 sigma along a line.
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  and [`print()`](https://rdrr.io/r/base/print.html) report both
  distances, and
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  returns the planar table as `opt_dist_2d`; `opt_dist` and the
  [`kernel_dist()`](https://wpeterman.github.io/multiScaleR/reference/kernel_dist.md)
  default are unchanged.

## multiScaleR 0.7.0

CRAN release: 2026-07-01

- CRAN resubmission: reduce Windows incoming check time by loading
  cached vignette objects for slow fitted-model summaries and plots. The
  calls used to regenerate those objects remain visible in the
  vignettes, and the cache can be rebuilt with
  `data-raw/generate_vignette_cache.R`.
- Vignettes are self-contained for CRAN rebuilds. The main guide uses
  package data and bundled example objects rather than downloading
  precomputed objects from GitHub during vignette setup.
- [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)
  is faster when profiling models with multiple expensive covariates.
  Along the profile grid only the profiled covariate’s sigma changes, so
  the kernel-weighted columns of the other covariates are now computed
  once and reused, and only the profiled covariate is re-evaluated at
  each grid point. The reproducible benchmark in
  `tools/benchmarks/profile_sigma_covariate_reuse_benchmark.R` checks
  that the profile values match the legacy full-recompute loop before
  timing. On the local benchmark, the current path was 2.61x faster for
  four landscape metrics and 2.40x faster for four weighted surface
  metrics.
- Internal: the covariate-weighting step of `kernel_scale_fn()` is
  factored into `.msr_kernel_cov_w()` (which can compute a single
  covariate column), and the objective accepts a precomputed covariate
  matrix via a new `cov_w` argument. Behavior of the optimizer and the
  profile-likelihood intervals is unchanged.
- [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  and scale profiling now provide metric-specific guidance when fragile
  landscape metrics cannot be scaled because the derived covariate is
  all `NA` or has zero variance. The messages call out the common
  failure modes for `iji`, `siei`, and `msiei`, and the landscape-metric
  documentation now recommends prescreening these metrics before
  optimizing their scales.

## multiScaleR 0.6.36

- [`landscape_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md)
  gains nine categorical metrics, all reproducing the values returned by
  the `landscapemetrics` package (FRAGSTATS conventions) for both the
  fixed-buffer path and the FFT raster projection.
- Configuration: `"iji"` (interspersion and juxtaposition), the evenness
  of the adjacencies among different classes. Like contagion, it is
  built from the per-window class-pair co-occurrence matrix that already
  powers `"contag"`, so it adds no extra convolutions.
- Information theory (Nowosad & Stepinski 2019): `"ent"` (marginal
  entropy), `"condent"` (conditional entropy), `"joinent"` (joint
  entropy), `"mutinf"` (mutual information), and `"relmutinf"` (relative
  mutual information). These separate composition from configuration,
  which the diversity and contagion metrics confound. The `base`
  argument now sets the logarithm base for these entropies as well as
  the diversity metrics; set `base = 2` for bits, matching
  `landscapemetrics`. The ratio metrics (`"relmutinf"`, `"iji"`) are
  unaffected by `base`.
- Class-level metrics, supplied through a new `class` argument naming
  the focal class: `"clumpy"` (clumpiness index, -1 to 1), `"pland"`
  (percentage of landscape), and `"ca"` (class area in hectares).
  `class` is required for these three metrics and is not accepted for
  any other metric.
- The landscape-metric vignette gains tables for the new families and a
  worked example contrasting composition (`"ent"`) with configuration
  (`"mutinf"`, `"clumpy"`).

## multiScaleR 0.6.35

- [`surface_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md)
  gains the `"sdr"` metric (surface area ratio): the percentage by which
  the true 3D surface area of the neighborhood exceeds its flat
  projected area. It behaves as a continuous edge-density analog and
  uses the same quad triangulation as
  [`geodiv::surface_area()`](https://rdrr.io/pkg/geodiv/man/surface_area.html).
  Unlike [`geodiv::sdr()`](https://rdrr.io/pkg/geodiv/man/sdr.html),
  which rescales the surface to a unit range and is dimensionless,
  multiScaleR computes `"sdr"` in physical units (real elevation values
  and the real cell size), so a tilted plane of slope `s` returns
  `(sqrt(1 + s^2) - 1) * 100`. The physical definition is the
  interpretable one for terrain and, unlike the rescaled version, is
  FFT-projectable.
- `"sdr"` joins `"sdq"` as a neighbor-based surface metric (it caches
  raster cell IDs and its projection matches point extraction to a small
  boundary tolerance). Kernel weighting is not offered for the
  slope/area family.

## multiScaleR 0.6.34

- [`surface_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md)
  gains a `weighted` argument. With `weighted = TRUE`, the distribution
  metrics (`"sa"`, `"sq"`, `"ssk"`, `"sku"`) are computed as
  kernel-weighted moments: each cell is weighted by the model’s distance
  kernel (gaussian, exp, or expow) and the optimized parameter is the
  kernel scale (sigma) rather than a hard neighborhood radius. Because
  the weights vary smoothly with sigma, the likelihood is smooth in the
  scale parameter, so
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  estimates the scale of effect of heterogeneity with a standard error,
  exactly as it does for a kernel-weighted mean. The default
  (`weighted = FALSE`) is unchanged.
- Weighted surface metrics are supported with every kernel, including
  `"expow"`, since they use the kernel (and its shape). Weighting is not
  available for the slope metric `"sdq"`, and the scale is always
  optimized (no fixed `radius`).
- Projection of weighted `"sq"`, `"ssk"`, and `"sku"` uses
  kernel-weighted FFT power sums; weighted `"sa"` uses the compiled
  focal pass, now generalized to accept per-cell weights (a 0/1 mask
  reproduces the unweighted result exactly).
- Added a vignette section contrasting hard-radius and kernel-weighted
  roughness.

## multiScaleR 0.6.33

- [`surface_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md)
  gains three metrics: `"ssk"` (skewness) and `"sku"` (excess kurtosis),
  which describe the shape of the neighborhood value distribution, and
  `"sdq"` (root mean square slope), which describes local gradient
  steepness or ruggedness. With `"sa"` and `"sq"` this completes the
  dispersion, distribution-shape, and slope families of gradient surface
  metrics. `"ssk"` and `"sku"` match `geodiv`’s adjusted-skewness and
  excess-kurtosis defaults; `"sdq"` matches
  [`geodiv::sdq()`](https://rdrr.io/pkg/geodiv/man/sdq.html) after
  accounting for cell resolution (multiScaleR reports a true slope,
  dividing the gradient by the cell size).
- Raster projection of `"ssk"`, `"sku"`, and `"sdq"` uses FFT
  convolution. The moment projections center on the global raster mean
  first to avoid floating-point cancellation in the third and fourth
  power sums. Like the landscape edge metrics, `"sdq"` caches raster
  cell IDs and its projection agrees with point extraction to within a
  small boundary tolerance.
- Added the `surface_metric_covariates` vignette section demonstrating
  the shape and slope surfaces.

## multiScaleR 0.6.32

- Added
  [`surface_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md),
  a new covariate specification for continuous surface texture metrics,
  alongside the existing
  [`kernel_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md)
  and
  [`landscape_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md).
  Two metrics are supported in this release: `"sa"` (average roughness,
  the mean absolute deviation from the neighborhood mean) and `"sq"`
  (root mean square roughness, the sample standard deviation of the
  neighborhood values). Both definitions match the `geodiv` package.
  These metrics summarize within-neighborhood heterogeneity of a
  continuous raster (elevation, NDVI, canopy height, temperature, and
  similar surfaces) rather than its mean, so they complement
  [`kernel_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md).
  The buffer radius can be fixed or optimized, and the covariates flow
  through
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md),
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md),
  and
  [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  exactly like landscape metrics.
- [`surface_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md)
  projections in
  [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  compute `"sq"` with fast Fourier transform (FFT) convolution and
  `"sa"` with an exact masked focal pass. Average roughness has no
  closed-form FFT decomposition, so `"sa"` is projected with a compiled
  focal routine (`surface_sa_focal_cpp`) rather than an R closure; this
  is exact and roughly twice as fast as the equivalent
  [`terra::focal()`](https://rspatial.github.io/terra/reference/focal.html)
  call in benchmarks. Surface metrics require a continuous raster with
  square cells.
- Added `geodiv` to `Suggests`; the surface-metric tests use it as a
  validation oracle and are skipped when it is not installed.
- Added the `surface_metric_covariates` vignette, which walks through
  defining, fitting, optimizing, and projecting surface texture
  covariates and how to interpret roughness at different scales.

## multiScaleR 0.6.31

- [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  no longer queries system RAM on every call. The `next_run`
  recommendation previously invoked
  [`estimate_multiscale_ram()`](https://wpeterman.github.io/multiScaleR/reference/estimate_multiscale_ram.md)
  at the end of each fit, which shelled out to an external process
  (PowerShell on Windows) and rebuilt the optimization context; under
  load this could make
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  appear to hang after the optimization had finished. The parallel
  worker-count suggestion is now obtained only on demand by calling
  [`estimate_multiscale_ram()`](https://wpeterman.github.io/multiScaleR/reference/estimate_multiscale_ram.md)
  directly. `next_run$n_cores` is now `NULL`.
  [`estimate_multiscale_ram()`](https://wpeterman.github.io/multiScaleR/reference/estimate_multiscale_ram.md)’s
  own RAM query is also bounded by a 5-second timeout so it degrades to
  `NA` instead of blocking.
- [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  now precomputes distance-binned summaries of kernel-weighted
  covariates (`bin = TRUE`, `nbins = 256` by default).
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md),
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md),
  and the screened-start path evaluate kernel covariates from these
  summaries in O(nbins) per point instead of iterating every buffer cell
  on each optimizer evaluation. The per-evaluation cost becomes
  independent of `max_D`, making optimization roughly 10-80x faster in
  benchmarks (the speedup grows with the number of points and the buffer
  size), while recovering sigma to within ~1e-5 (relative) of the exact
  per-cell result. Set `bin = FALSE` to force the exact path.
- Added a “lean” storage mode (`kernel_prep(store_cell_data = FALSE)`)
  that drops the per-cell `d_list`/`raw_cov` data when every covariate
  is kernel-type, retaining only the binned summaries. This reduces the
  `multiScaleR_data` memory footprint by roughly 30-40x in benchmarks
  and is sufficient to optimize, profile, and refit. Cell-level data are
  retained automatically when landscape-metric covariates are present.
- [`estimate_multiscale_ram()`](https://wpeterman.github.io/multiScaleR/reference/estimate_multiscale_ram.md)
  and
  [`print.multiScaleR_data()`](https://wpeterman.github.io/multiScaleR/reference/print.multiScaleR_data.md)
  now report binned summary sizes and handle lean inputs.
- [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  now stores each point’s extracted cell values as a dense or sparse
  matrix, whichever is smaller (continuous and categorical layers store
  dense; low-prevalence binary layers stay sparse), so `raw_cov` memory
  is never worse than before and is ~1.5x smaller for continuous
  rasters.
  [`scale_type()`](https://ggplot2.tidyverse.org/reference/scale_type.html)
  evaluates dense values in vectorized R, matching the compiled sparse
  path to machine precision while avoiding per-cell sparse random
  access; this speeds up the exact (`bin = FALSE`) per-cell weighting
  and removes the repeated sparse-to-dense conversion in the
  landscape-metric path. (One-time
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  and landscape optimization wall-clock change little, as those are
  dominated by raster extraction and the C++ metric computation
  respectively.)
- Landscape-metric optimization is ~3.4-4.2x faster: the source raster’s
  categorical encoding is validated once in
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  instead of being re-scanned (with a per-call
  [`unique()`](https://rspatial.github.io/terra/reference/unique.html)
  class detection) on every optimizer evaluation. Optimized radii are
  unchanged. Direct calls to the landscape metric helpers still validate
  by default.
- Hardware detection (physical/logical cores and total system RAM) is
  now memoized, so
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  no longer spawns a PowerShell process to query RAM on every call when
  populating its parallel-worker recommendation.

## multiScaleR 0.6.30

- Added
  [`estimate_multiscale_ram()`](https://wpeterman.github.io/multiScaleR/reference/estimate_multiscale_ram.md)
  to report
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  memory use, conservative parallel RAM budgets, and recommended worker
  counts based on available RAM and physical CPU cores while reserving
  two cores
- Added a preflight warning in
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  when requested parallel workers exceed the RAM-based budget estimated
  for the current
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  payload

## multiScaleR 0.6.29

- Added aggregation index (`ai`) as a supported
  [`landscape_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md)
  metric, including fixed-buffer, optimized-radius, and FFT raster
  projection paths with accuracy checks against `landscapemetrics`
- Hardened
  [`summary.multiScaleR()`](https://wpeterman.github.io/multiScaleR/reference/summary.multiScaleR.md)
  argument handling so optional arguments such as `prob` and `profile`
  are validated consistently
- Clarified screened-start documentation for `n_cores` and Windows PSOCK
  behavior, and added real-worker regression coverage

## multiScaleR 0.6.28

- Parallelized short screened-start optimization attempts in
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  using the same `n_cores` allocation as the main optimization when
  `start_strategy = "screen"`
- Added a serial fallback path if parallel screening fails, and added
  regression coverage for core allocation behavior in screening

## multiScaleR 0.6.27

- Expanded the landscape metric vignette workflow with release-ready
  examples, including fixed-radius metric projection guidance
- Added optional parallel covariate profiling in
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)
  via `n_cores` and documented practical core-selection guidance in
  vignettes
- Added regression coverage for standalone fixed-radius landscape metric
  projection and serial-versus-parallel sigma profile parity

## multiScaleR 0.6.26

- Refined optimization diagnostics and next-run restart messaging in
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  documentation and tests
- Updated vignette guidance for iterative optimization workflows

## multiScaleR 0.6.25

- Added `next_run` recommendations to
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  output with follow-up starting values and a diagnostic-informed
  `max_D` suggestion
- Suppressed benign package attach warnings in marginal-effect and PSOCK
  helper fallback loads so local checks do not fail on R patch-version
  mismatches alone

## multiScaleR 0.6.24

- Corrected
  [`aic_tab()`](https://wpeterman.github.io/multiScaleR/reference/aic_tab.md)
  roxygen registration so package checks generate the proper help alias
  and no longer warn about missing documentation entries

## multiScaleR 0.6.23

- Added a regression test that asserts the package’s expected public
  exports remain available in the installed namespace

## multiScaleR 0.6.22

- Restored missing exports for model-selection and simulation helpers
  used in package vignettes, including
  [`aic_tab()`](https://wpeterman.github.io/multiScaleR/reference/aic_tab.md),
  [`bic_tab()`](https://wpeterman.github.io/multiScaleR/reference/bic_tab.md),
  [`sim_rast()`](https://wpeterman.github.io/multiScaleR/reference/sim_rast.md),
  [`sim_dat()`](https://wpeterman.github.io/multiScaleR/reference/sim_dat.md),
  and
  [`sim_dat_unmarked()`](https://wpeterman.github.io/multiScaleR/reference/sim_dat_unmarked.md)

## multiScaleR 0.6.21

- Added an opt-in screened start strategy for
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  that scouts sigma values with log-spaced prescreening and short serial
  screening runs before a single full optimization

## multiScaleR 0.6.20

- Hardened
  [`plot_marginal_effects()`](https://wpeterman.github.io/multiScaleR/reference/plot_marginal_effects.md)
  for wrapped/nested fitted models such as
  [`amt::fit_clogit()`](https://rdrr.io/pkg/amt/man/fit_clogit.html)-style
  objects
- Added regression coverage for marginal effect plots built from nested
  `clogit` analysis models

## multiScaleR 0.6.19

- Counted one optimized parameter per fitted `sigma`/shape term in
  [`aic_tab()`](https://wpeterman.github.io/multiScaleR/reference/aic_tab.md),
  [`bic_tab()`](https://wpeterman.github.io/multiScaleR/reference/bic_tab.md),
  and
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)
  AICc calculations
- Rejected AIC/BIC comparisons when models use different observation
  sets, even if the sample sizes match
- Propagated [`.libPaths()`](https://rdrr.io/r/base/libPaths.html) and
  `R_LIBS*` settings to PSOCK workers for more reliable project-local
  parallel optimization on Windows
- Added an `opt_distance` summary alias alongside the existing
  `opt_dist`

## multiScaleR 0.6.18

- Reconciled the merged landscape metric branch with a projection fix
  for fitted models that use only a subset of cached raster covariates
- Added regression coverage for
  [`kernel_scale.raster()`](https://wpeterman.github.io/multiScaleR/reference/kernel_scale.raster.md)
  when stored `scale_vars` include unused source layers

## multiScaleR 0.6.17

- Added a landscape metric covariates vignette demonstrating explicit
  [`msr_vars()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md)
  specifications with 100 spatial sample points
- Linked the quick-start guide to the landscape metric covariate
  workflow

## multiScaleR 0.6.16

- Added
  [`msr_vars()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md),
  [`kernel_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md),
  and
  [`landscape_var()`](https://wpeterman.github.io/multiScaleR/reference/msr_vars.md)
  specifications for explicit derived raster covariates
- Allowed multiple covariate transformations, such as kernel means and
  fixed landscape metrics, to be derived from the same source raster
  layer
- Added exploratory raster projection support for specified landscape
  metric covariates

## multiScaleR 0.6.15

- Added internal fixed-buffer SHDI helpers for exploratory landscape
  metric support
- Added FFT-based SHDI raster projection prototype and reference tests
- Added internal fixed-buffer and FFT projection prototypes for edge
  density
- Expanded exploratory landscape metric helpers to
  composition/diversity, total edge, landscape shape,
  percentage-like-adjacency, and contagion metrics
- Added compiled fixed-buffer metric primitives to improve repeated
  point-level landscape metric calculations
- Added FFT raster projection support for exploratory landscape shape
  index calculations

## multiScaleR 0.6.14

- Improved model-data, predictor, and log-likelihood handling for
  wrapped model objects
- Added regression coverage for nested `clogit` wrappers in serial and
  PSOCK optimization
- Avoided recoverable model-data warnings in marginal effect plots

## multiScaleR 0.6.13

CRAN release: 2026-04-18

- Added a Windows R-devel compatibility shim for Rcpp header compilation

## multiScaleR 0.6.12

- Forced C++17 compilation for compatibility with CRAN Windows R-devel
  checks

## multiScaleR 0.6.11

- Fixed PSOCK optimization for unqualified model calls such as
  `glm.nb()` after
  [`library(MASS)`](http://www.stats.ox.ac.uk/pub/MASS4/)

## multiScaleR 0.6.10

- Preserved original sparse kernel dot-product behavior for complete
  raster layers
- Preserved point row identities across
  [`kernel_prep()`](https://wpeterman.github.io/multiScaleR/reference/kernel_prep.md)
  outputs used during optimization
- Ensured PSOCK workers use the same multiScaleR code as the main R
  session
- Fixed complete-case row alignment when fitted model frames retain
  original row names

## multiScaleR 0.6.8

- Added linear and user-specified sigma grids to
  [`profile_sigma()`](https://wpeterman.github.io/multiScaleR/reference/profile_sigma.md)

## multiScaleR 0.6.7

- Fixed singular-Hessian fallback SE values to remain numeric
- Excluded missing raster cells from sparse kernel weighted averages

## multiScaleR 0.6.6

CRAN release: 2026-04-13

- Added an optional custom refit hook for model classes that cannot use
  default model updates
- Improved internal model refitting and log-likelihood dispatch for
  broader model support

## multiScaleR 0.6.5

- Added structured optimization diagnostics and a
  [`diagnostics()`](https://wpeterman.github.io/multiScaleR/reference/diagnostics.md)
  accessor
- Fixed complete-case alignment in multiscale optimization inputs
- Updated vignettes and restored
  [`multiScale_optim()`](https://wpeterman.github.io/multiScaleR/reference/multiScale_optim.md)
  export handling

## multiScaleR 0.6.4

- Added sigma profiling and plot methods
- Expanded plotting tests and updated vignettes
- Streamlined GitHub Actions checks on direct pushes

## multiScaleR 0.6.3

- Made profile-likelihood CIs optional in `summary`
- Updated vignettes and compressed example data

## multiScaleR 0.6.2

- Expanded test coverage
- Improved error messaging

## multiScaleR 0.6.1

- Fixed test error

## multiScaleR 0.6.0

- Added unit testing

## multiScaleR 0.5.0

CRAN release: 2026-03-26

- Updated handling of edge and NA values in `kernel_scale.raster`
- Updated `kernel_scale.raster` to create ‘dummy’ layers for site effect
  variables
- Added vignette on spatial projections
- Submitted to CRAN

## multiScaleR 0.4.6

- Updated handling of mixed effects models
- Updated error handling

## multiScaleR 0.4.5

CRAN release: 2025-09-02

- Added `verbose` argument to functions to optionally supress console
  printing
- Made updates for CRAN checks

## multiScaleR 0.4.4

- Updated `kernel_scale.raster` documentation and clamping defaults

## multiScaleR 0.4.3

- Updated handling of zero-infalted models in `plot_marginal_effects`

## multiScaleR 0.4.2

- Update dependencies to pass CRAN checks
- Added hex sticker
- Added `rhub.yaml`
- Updated to pass CRAN checks

## multiScaleR 0.4.1-2

- Updated vignette to demonstrate fitting of zero-inflated model

## multiScaleR 0.4.1-1

- Updated `aic_tab` and `bic_tab` to properly check model types.
- Fixed bug in `kernel_scale.raster`

## multiScaleR 0.4.1-0

- Updated calculation of cumulative distance
- Added marginal effects plot function `plot_marginal_effect`
- Updated `kernel_scale.raster`

## multiScaleR 0.4.0-1

- Updated `sim_rast` for efficiency. Uses custom fft

## multiScaleR 0.4.0-0

- Incorporated scaling & centering `kernel_scale.raster`
- `scale_opt` is now deprecated in `kernel_scale.raster`; replaced with
  `multiScaleR` argument.
- Updated package data file structure
- Passes CRAN checks

## multiScaleR 0.3.1-4

- Updates to better generalize across model classes

## multiScaleR 0.3.1-3

- Updated parallel processing handling to generalize use across model
  classes

## multiScaleR 0.3.1-2

- Updated default `pct_wt` from 0.95 to 0.975 when smoothing raster
  layers
- Fixed kernel_scale.raster error handling

## multiScaleR 0.3.1-1

- Fixed bug in raster smoothing
- Added na.rm argument

## multiScaleR 0.3.1-0

- Implemented fft smoothing of rasters
- Removed NLMR and RandomFields dependencies

## multiScaleR 0.3.0-5

- Fixed bug causing optimization failure if only a single spatial
  covariate was used.

## multiScaleR 0.3.0-4

- Updated documentation and created a PSOCK variable to force PSOCK
  cluster when using unix

## multiScaleR 0.3.0-3

- Updated variable checks of `multiScale_optim`
- Removed use of `method` and `opt_parallel` variables. Method is always
  ’L-BFGS-B\` and if cores \> 1 is specified, parallelization is
  implicit.

## multiScaleR 0.3.0-2

- Uses sparse matrices for reduced memory demands

## multiScaleR 0.3.0-1

- Updated kernel density functions to c++ for speed

## multiScaleR 0.2.0-8

- Updated parallelization to use forking when operating on a Unix OS
- Updated DESCRIPTION file to reflect necessary dependencies

## multiScaleR 0.2.0-7

- Updated simulation function to create repeat sampling data
- Updated vignette to demonstrate use of `multiScaleR` with `unmarked`.

## multiScaleR 0.2.0-6

- Bug fixes
- Added ‘join_by’ command when optimizing `unmarked` models with stacked
  data formats

## multiScaleR 0.2.0-3

- Updated error handling across core functions

## multiScaleR 0.2.0-2

- Fixed bug preventing optimization using unmarked models

## multiScaleR 0.2.0-1

- Modified formatting of vignette document

## multiScaleR 0.2.0

- Modified `multiScaleR_optim` to reduce size of final optimized object.
- Completed vignette: use ‘build_vignettes = TRUE’ when installing
- Updated code to accomodate lme4 and other model classes supported by
  `insight` package.

## multiScaleR 0.1.5

- Updated plot function to show 95% confidence interval of scale of
  effect distance
- Updated summary function to report mean and 95% scale of effect
  distance
- Updated example data included with package to demonstrate more
  extensive use of package
- Future addition – A vignette demonstrating the use of the package

## multiScaleR 0.1.4

- Cleaned code
- Added documentation and examples to `multiScale_optim`

## multiScaleR 0.1.3

- Corrected issue with distance weighting function
- Updated how parameters are scaled

## multiScaleR 0.1.2

- Fixed bug in optimization function

## multiScaleR 0.1.1

- Fixed trap that was causing optimization with ‘fixed’ and ‘expow’ to
  fail
- Updated plot and kernel_dist functions

## multiScaleR 0.1.0

- Initial commit. Bugs and issues present, needed for class
