multiScaleR (development version)
---------------------------------

* `summary()` of a `multiScale_bayes()` fit from joint Laplace
  (`method = "laplace"`) or uncorrected marginal Laplace now marks its group
  SDs as exploratory, and the NB2 size of an NB2 model. Each `group_sd`
  table, and the `dispersion` table of an NB2 model, gains a logical column
  `exploratory`. New last elements, `group_sd_caution` and
  `dispersion_caution`, name the quantities and point to NUTS, and
  `summary()` repeats them in a message. No row is dropped and no number
  changes. In simulation-based calibration of the bundled annual design,
  central 95% intervals from either approximation held the site-effect SD in
  3% of simulated data sets, against 93% for NUTS, and the NB2 size in 42%
  and 44%, against 92%.

* `simulate_bayes_prior()` gains `return_parameters = FALSE`. With `TRUE`,
  the result adds `parameters`, the complete parameter list behind each
  simulated data set, laid out like `object$parameters`, which a
  simulation-based calibration check needs. The responses for a given seed
  are unchanged.

* `vignette("v15-bayesian-computation")` has a new section, "Check that a
  computation is calibrated", that explains simulation-based calibration and
  reports it for every method on the bundled annual design. NUTS and the
  corrected slice sampler showed no detectable miscalibration. Joint Laplace
  and uncorrected marginal Laplace failed for group SDs (95% coverage of the
  site-effect SD 0.03, of the NB2 size 0.42 and 0.44). The
  importance-corrected marginal method was the only approximation that
  passed (83 data sets), and it took longer per fit than NUTS. `?multiScale_bayes`
  summarizes the evidence under "Choose a computation method", and
  `inference_metadata` still records calibration as `"not_established"`. The
  harness that produced the evidence is a developer script in
  `tools/validation/sbc/` of the source repository, not an export. The
  vignette's stored slice-sampling runs were regenerated with the corrected
  slice-sampler start; they still fail their checks, as the text says.

* `?multiScale_optim` ("Speed up the search") now advises leaving some
  processors idle when you refit `glmmTMB` models. On a Windows laptop with
  20 logical processors, `glmmTMB` refits ran 5 to 300 times slower once
  every logical processor was busy with other R work, while `glm()` refits
  ran about twice as slowly. Keep `n_cores`, plus any other R jobs, below the
  number of logical processors.

* `vignette("v11-spatial-fields")` has a new section, "Know how far to trust
  the intervals", that replaces the statement that coverage with a spatial
  field had not been evaluated. In 1,200 simulated data sets (100 points, one
  layer, true sigma 500 m, an exponential field independent of the
  covariates, Poisson or binary responses), sigma estimates were close to the
  truth, but 95% Wald intervals held sigma in 85% to 92% of data sets, the
  landscape coefficient in 82% to 92%, and the intercept in 70% to 92%. Fits
  that left out the field did far worse. The fit-object help
  (`?"multiScaleR-class"`) describes these intervals as approximate and states
  the limits of the evidence.

* New experimental `kernel_shape_check()` asks whether the data agree with a
  fitted kernel's shape. For one kernel-mean covariate of a `stats::glm()`
  fit from the default refit backend (Poisson, binomial, or Gaussian), it
  splits each point's buffer into 32 rings, fits a smooth distributed lag
  over the ring means with `mgcv`, and tests the fitted kernel against that
  curve with a likelihood-ratio test on 5 lag directions. In simulations of
  6000 correctly specified Poisson fits, the test rejected at a rate of 0.044
  at the 0.05 level. `plot()` draws the lag curve and its band beside the
  curve the kernel implies. A new section of
  `vignette("v09-estimates-and-intervals")`, "Check the kernel's shape",
  shows how to read it: a second hump or a sign change points to two scales
  for one layer, a hump of another width to `kernel = "expow"`, and weight at
  the last ring to a wider `max_D`. The AIC contrast it prints is
  descriptive only. Its arguments and output may change.

* `vignette("v13-bayesian-scales")` has a new section, "Let the scale differ
  among species", on experimental community models. Stacked rows of species
  and sites with `scales = list(habitat = ~ trait + (1 | species))` give each
  species its own scale, a trait trend in log scale, and an estimated scatter
  of species around it (tau). The section reports what 2250 simulated
  communities showed about the trait test, species scales, and the prior on
  tau, and when pooling misleads. `?multiScale_bayes` has a matching section.
  No fitting code changed for this.

* `multiScale_bayes(method = "laplace")` now warns whenever a scale formula
  has a random intercept, such as `(1 | year)` or `(1 | species)`. Joint
  Laplace overstated the between-group SD of log scale in every comparison
  with NUTS, for the annual example of `vignette("v15-bayesian-computation")`
  and for simulated communities. The fit itself is unchanged.

* Scale group labels in `posterior_scales()`, `predict_scales()`, and the
  diagnostic tables now show numeric scale covariates to three significant
  digits, or to more when needed to tell two values apart, as in
  `trait=-0.671, species=sp01` rather than
  `trait=-0.671007556254786, species=sp01`. Rows are still grouped by their
  full-precision values. A fit saved by an earlier version keeps the labels
  stored with it.

* The default refit of `multiScale_optim()` now replays the model's fitting
  call where the model was fitted, with the new data bound as `data`. For a
  model fitted at top level, it replayed the call inside `multiScaleR`, where
  a name finds base functions and the package's imports before your
  workspace. `lme4::glmer(..., nAGQ = q)` then received `base::q()` and
  stopped with "comparison (>) is possible only for atomic and list types",
  and `mgcv::gam(..., gamma = gamma)` received `base::gamma()`. An `lme4`
  model fitted at top level to a data frame named `data` fared worse. lme4's
  `update()` method looks for `data` in the formula's environment first, so
  every refit used that data frame instead of the new covariates. The
  likelihood never changed, and the search returned the lower search bound in
  a test, without an error. The refit no longer calls lme4's `update()`
  method. Fits that worked before give the same estimates, and refitted
  models now store a package-qualified call, such as `stats::glm(...)`, as
  models fitted inside functions already did. The explicit `refit_fn` example
  in `?multiScale_optim` now evaluates the call in the formula's environment
  rather than in a frame inside `multiScaleR`, and the help warns against an
  `update()`-based `refit_fn` for `lme4` fits.

* A model fitted by a helper function that receives its formula as an
  argument, as in `fit_one <- function(formula, d) glm(formula, data = d,
  family = poisson)`, can now be optimized. Its call names `formula`, which
  outside the helper finds `stats::formula()`, so the first refit stopped
  with "object of type 'closure' is not subsettable". When the call holds its
  formula as a name or an expression rather than written out, the refit now
  uses the model's own formula, the value that argument had when the model
  was fitted, so a different object under the same name cannot replace it.
  A name that finds only a function of the same name, such as a helper's
  argument that no longer exists, now stops `multiScale_optim()` before the
  search, with the advice given for names that cannot be found.

* `multiScale_joint()` now builds the offset model of each data set that
  shares a coefficient (`share`) the same way, by replaying the model's call
  where the model was fitted. It called `update()` from inside `multiScaleR`,
  so a model fitted inside a function whose call names a local object, such
  as a `family` object, stopped the joint fit with "Could not refit ... with
  its shared coefficient as an offset", and a workspace object named like a
  base function lost to that function.

* Slice sampling in `multiScale_bayes()` (`method = "slice"`) now starts each
  chain's response coefficients at a draw from the Gaussian approximation to
  their conditional posterior that the coefficient update already uses. Chains
  used to start the coefficients near zero. For non-Gaussian responses with a
  strong effect, that start can lie so far from the posterior that the
  coefficients stayed near zero for thousands of iterations; simulations found
  this in Poisson models. In simulation-based calibration of a Poisson model
  with one shared scale, 95% intervals for the coefficients and the log
  likelihood held the true values in 77% to 78% of 60 simulated data sets
  before the change and in 90% to 97% of 59 after it. Slice draws for
  Poisson, binomial, and negative binomial responses change. Gaussian
  responses, whose coefficients are drawn exactly, and the other methods are
  unchanged. Mixing is still slow: 27 of those 59 fits failed the chain checks
  at the default settings, so `method = "sample"` (NUTS) remains the better
  choice. Refit earlier slice results for non-Gaussian responses, or compare
  them with a NUTS fit.

* The default refit search of `multiScale_optim()` for smooth kernels now
  starts from the best point of a coarse grid of sigma values and searches on
  the log scale of sigma (`start_strategy = "grid"`, the new default). The
  grid has 7 values for one optimized scale and 5 per scale for two or three;
  with four or more scales, 7-value scans of each sigma in turn choose the
  start. The single start at 0.275 times `max_D` often took its first step to
  the edge of the search range and stopped on a lesser peak of the
  likelihood. In a simulation with one or two Gaussian scales it ended more
  than 0.5 log-likelihood units below the best optimum in 5.4% of fits,
  against 0.9% for the grid start, at about the same number of refits.
  Estimates change for fits that missed the best optimum and otherwise move
  only within the optimizer's tolerance. Standard errors use the same Hessian
  as before. `diagnostics(fit)$start_grid` stores the grid and its
  log-likelihoods, and `start_strategy = "single"` reproduces the earlier
  search exactly. Models that optimize the radius of a landscape metric or
  an unweighted surface metric keep the single start by default, because
  their likelihood changes in steps. Fixed kernels keep the screened start,
  and a supplied `par`, a `radius_grid`, and the analytic backends are
  unchanged.

* A screened or grid start on a search bound that stays there, because the
  best fit lies at the bound, is no longer reported as a stalled search. The
  candidate scales at the ends of the screening scans now equal the bounds
  exactly rather than differing in the last digit.

* New experimental `profile_predict()` gives confidence limits for the
  expected response, or the linear predictor, that include uncertainty in the
  kernel scales. At every sigma vector the data support, it refits the
  coefficients, and it adds `sqrt(2 * (LL - cutoff))` conditional standard
  errors on each side of that vector's link-scale prediction. The limits are
  the union over those vectors, which extends profile-wise analysis (Simpson
  and Maclaren 2023). One or two smooth scales are searched on a refined log
  grid over the region their profiles support, and three or more use the
  union of univariate profiles, labeled approximate. It works with the
  `"refit"`, `"profile_glm"`, and `"joint_nb2"` backends at fitted rows and
  new points, holds hard radii at their estimates (`conditional_on`), flags
  and warns when the supported scales reach `min_D` or `max_D`
  (`open_at_bound`), and reports sigma-only limits for each scale. In a
  coverage simulation, the conditional limits of `predict()` covered 0.82 to
  0.92 against a nominal 0.95. The grid limits covered 0.940 to 0.961 in 17
  of 18 scenarios at 1.10 to 1.27 times the conditional width, and 0.937 with
  two correlated scales and counts at 300 points.

* `profile_predict()` also maps its limits across a raster of source
  layers. At every supported sigma vector it smooths the layers, standardizes
  them with that vector's training mean and standard deviation, and with
  `raster_args = list(clamp = TRUE)` clamps them to that vector's training
  range, then keeps running lower and upper limits for every cell. It prints
  the number of vectors and an estimated time first. `n_cores` now also runs
  the predictions at the supported vectors on parallel workers, for points
  and maps, and `max_vectors` caps the number of vectors a map uses.

* `cross_validate()` and `cross_validate_glm()` can record a log score for
  Gaussian fits. Request it with
  `metrics = c("rmse", "mae", "neg_log_score")`, and the defaults stay
  `rmse` and `mae`. Each fold freezes its training residual variance, the
  training deviance divided by the number of analysis rows, and scores the
  held-out rows with a normal density at that variance. The value is stored
  in `training[[fold]]$gaussian_density` and in a `residual_sd` column of
  `predictions`. `cv_tab()` and `select_cv()` compare a Gaussian log score
  only with other Gaussian results.

* The `multiScaleR-kernels` help page now explains where a kernel draws its
  weight. Each cell weighs the most at the point, but a ring of cells at
  distance d holds more cells as d grows, so the ring with the most total
  weight lies at d = sigma for the Gaussian and negative exponential kernels.
  Only about 39% of a Gaussian kernel's planar weight lies within sigma of the
  point. The page cites Huck et al. (2025), who call the buffer version of
  this focal area bias.

* The same page names a likely reason that a sigma estimate keeps following
  `max_D` outward. Aue et al. (2012) found that distance weighting turns the
  humped correlation-by-scale curves of buffer analyses into saturation
  curves with no clear maximum. When `profile_sigma()` shows a likelihood that
  rises toward the upper limit without an interior peak, report the profile
  and describe the scale as broad.

* `vignette("v09-estimates-and-intervals")` has a new section, "Test two
  scales for one layer". It enters one raster layer twice so that each copy
  gets its own sigma, and shows why the copies need different starting values
  in `kernel_prep()` and `multiScale_optim()`. With one shared start, the
  `"refit"` backend can return equal scales for both. The section compares
  the fit with a one-scale model by AICc and explains how to read the
  mirror-image joint surface from `profile_sigma_pair()`. New tests cover the
  workflow.

* Parallel `multiScale_optim()` searches (`n_cores > 1`) now send each worker
  one copy of the data its refits need. `optimParallel()` received the model,
  the binned or cell-level data, and the model's data as extra arguments and
  exported them inside an environment that carried them twice more, so each
  worker held three copies. On a 400-point test with cell-level data stored,
  each worker received 70 MB instead of 210 MB and used 211 MB less memory.
  In lean mode (`store_cell_data = FALSE`) it received 5.1 MB instead of
  15 MB. Parallel screening workers now also receive only the fields their
  refits read, 5.1 MB instead of 11.4 MB in lean mode. Estimates are
  unchanged.

* Before a parallel search or parallel screening, every worker now refits the
  model once at the starting scales, and `multiScale_optim()` stops if a
  worker fails, finds no finite log-likelihood, or disagrees with the main R
  session. PSOCK workers (always used on Windows) start without the objects
  in your R session, so a model whose fitting call names one, such as
  `glmmTMB(fml, data = md, family = fam)` run at top level, could not be
  refitted there. Every worker refit then failed silently, the search
  returned its starting values, and the warning blamed the starting model.
  The new error names the missing object.

* Parallel `profile_sigma()` runs (`n_cores > 1`) now send each worker the
  fit's data once. A slice sent each worker a function whose environment
  held the fitted object three times, and a profile (`method = "profile"`)
  sent such a function twice. On a 400-point test with cell-level data
  stored, each worker received 74 MB instead of 230 MB for a slice and
  instead of 461 MB for a profile. Without cell-level data, it received
  3.3 MB instead of 20 MB and 39 MB. Before profiling, every worker refits
  the model at the estimated scales, and `profile_sigma()` stops if a worker
  fails or disagrees with the main R session. A model whose fitting call
  names an object that exists only in your R session made a parallel
  profile report every value except the estimate as `"failed"`, without an
  error. A slice now starts at most one worker per covariate. Profile
  values are unchanged.

* Raster predictions with `raster_args = list(cores = 2)` or more now send
  each worker the prediction model once, and then only its share of the
  cells in each block. terra's parallel path sent every worker about 43 MB
  for each block, mostly terra's own call frames, whatever the size of the
  fit. On a 400-point test, each worker received 0.6 MB instead of 45 MB
  for a raster read in one block, and 0.6 MB instead of 171 MB in four
  blocks. Every worker first predicts the cells terra checks, and
  `predict()` stops if a worker fails or disagrees with the main R session,
  for example when the model's formula calls a function that exists only in
  your R session. Predictions are unchanged.

* `summary(fit, profile = TRUE)` no longer turns a failed profile refit into
  a limit. With the default refit backend, a failed refit counted as lying
  outside the interval, so a limit could land next to the failure. With the
  analytic backends (`"profile_glm"` and `"joint_nb2"`), a failed nuisance
  refit stopped `summary()` with an error. Such a limit is now `NA`, and its
  row is labeled `"profile-unresolved"` in the `interval_method` attribute of
  `opt_scale`. A refit whose likelihood is below the cutoff still counts
  toward the interval when the optimizer stops early, and the refit backend
  restarts such a refit before its value can end the interval, so optimizer
  warnings alone do not remove a limit. Repeated sigma values reuse cached
  refits exactly. With four or more scales, the analytic backends start
  refits from the nearest solved point and recheck each limit from the
  original starts. In a four-scale test this cut likelihood evaluations by
  about 45% with identical limits.

* `multiScale_joint()` profile limits now bound the region around the
  estimate where the likelihood stays within the cutoff. Previously a limit
  could jump to the search bound when the likelihood came back within the
  cutoff farther out. A new `disconnected` column in `$parameters`, and a
  printed note, flag such a second supported region, for example the common
  scale at `kappa = 0` under `scales = "footprint_scaled"`. Profile refits
  also start with `kappa = 0`, as the optimizer has since 1.1.0. A profile
  refit that finds a higher likelihood than the joint fit leaves that
  parameter's limits `NA` with a warning, instead of reporting limits around
  a fit that missed its optimum, and a profile that fails no longer stops the
  joint fit. Printed tables keep profile limits when only some limits are
  resolved, and a note names any unresolved (`NA`) limit.

* `profile_sigma()` gains `method = "profile"`, which refits the other scales
  of effect at each sigma value, so the curve is a profile likelihood rather
  than a slice. When layers are correlated, a slice can make a scale look
  well located while the profile shows a wide or second supported range.
  Each value starts from its neighbor's solution, and every value outside the
  cutoff is rechecked from independent starts. The result adds `status`,
  `verified`, and `supported` columns, the other scales at each value
  (`ridge`), the log-likelihood of the model without each covariate
  (`zero_effect`), and a warning when a profile beats the fitted model. The
  default is still `method = "slice"`. On the default backend, `n_cores` runs
  each covariate's profile as two warm chains, one on each side of the
  estimate, and exactly repeated refits are reused.

* `profile_sigma(refine = TRUE)` adds sigma values where the curve crosses the
  cutoff set by the new `level` argument, near its peak, and where it bends or
  changes sharply, up to 20 per covariate.

* On the analytic backends, `profile_sigma()` returns a `slope` column, the
  exact slope of the log-likelihood with respect to log(sigma) from the
  likelihood's gradient. `plot.sigma_profile()` uses it to draw a cubic curve
  between values (new argument `smooth`), so a coarse grid still shows the
  peak and bends.

* New experimental `profile_sigma_pair()` evaluates the likelihood on a grid
  of two scales, and its `plot()` method maps their joint region. It shows when
  two correlated layers can trade roles.

* `summary(fit, profile = TRUE)` first refits the model with each covariate's
  terms set to zero. When that model fits within the cutoff, every sigma in
  the search range is supported, so both limits are the search bounds and no
  search is run. The analytic backends now start refits from the nearest
  solved point with two or more scales (previously four or more), including
  root-finding steps inside the cutoff, and the refit backend reuses exactly
  repeated refits. Limits are unchanged; in two test fits the analytic
  backends used 69% to 82% fewer likelihood evaluations and the refit backend
  25% to 27% fewer refits.

* A `profile_sigma()` slice now gives `NA` for a value whose refit fails. It
  previously recorded the optimizer penalty (a log-likelihood of -1e60) on the
  default backend, and stopped with an error on the analytic and
  conditional-logistic backends.

* New experimental `scale_information()` measures, before any responses are
  collected, how much a set of survey sites is expected to tell you about a
  Gaussian or negative exponential kernel scale. It ranks candidate sites by
  the information they would add, and allocates additional sites across
  several plausible scales, optionally within stratum budgets. It takes
  inputs from `kernel_prep()` or `kernel_prep_by_group()` with `bin = TRUE`.

* `kernel_scale.raster()` maps Gaussian kernel means with `terra::focal()`
  when terra 1.9-50 or later is installed, also under the default
  `fft = TRUE`. The Gaussian window is separable, and terra evaluates it as
  two one-dimensional passes on several threads. On a 1000 x 1000 layer with
  missing cells, a Gaussian kernel mean took 0.05 to 0.11 s instead of 0.5 to
  2.4 s (8 to 22 times faster), with the same values to rounding error. Other
  kernels, `match_buffer = TRUE`, and the landscape and surface metrics keep
  the FFT.

* The FFT used by `kernel_scale.raster()` is faster. A kernel mean takes its
  value and weight sums from one complex transform instead of two
  (`match_buffer = TRUE` kernel means from one convolution instead of two),
  which made kernel means 1.3 to 2 times faster on a 1000 x 1000 layer. When
  a transform length has a prime factor above 100, which slows R's FFT
  sharply, it is now padded to the next length whose only prime factors are
  2, 3, and 5. At such lengths, kernel means and landscape and surface
  metrics ran 7 to 8.5 times faster. Values are centered before the
  transform, so layers with large values, such as elevation, lose less
  precision. Results agree with the previous version to rounding error.

* `plot.multiScaleR()` draws its interval band once. It drew one copy per
  plotted distance (200), whose transparency stacked into the solid band you
  see. The band looks the same.

* In lean mode (`store_cell_data = FALSE` with only kernel means),
  `kernel_prep()` and `kernel_prep_by_group()` no longer extract and store
  every point's cells before binning them. They find each buffer's cells
  directly on the raster grid, read the raster in windows of about 64 MB,
  and add each point's cells to its bins as they are read, so memory during
  preparation no longer grows with the number of cells per buffer. On a
  13-layer stack of 90-m cells with `max_D` = 8 km (about 25,000 cells per
  buffer), 1,000 points took 6 s instead of 79 s, and the R process peaked at
  1.3 GB instead of 5.9 GB. On three layers of 30-m cells, 1,000 points took
  0.7 s instead of 8.7 s with `max_D` = 1.5 km, and 2 s instead of 20 s with
  `max_D` = 3 km. The bins are identical, because each buffer is still the
  polygon `sf::st_buffer()` builds and every cell that shares area with it
  counts, so optimization starts from the same inputs. The starting
  covariates in `kernel_dat` agree to rounding error (within 1e-13).
  Unprojected points, points whose CRS differs from the raster's, and runs
  after `options(multiScaleR.fast_bins = FALSE)` still extract the cells.

* `cross_validate()` and `cross_validate_bayes()` now accept lean inputs
  (`store_cell_data = FALSE`) prepared with the new argument
  `bin_domain = "envelope"` of `kernel_prep()` and `kernel_prep_by_group()`.
  The default `bin_domain = "observed"` ends the distance bins at the largest
  cell distance, as before, so existing objects and fits do not change.
  `"envelope"` ends them at `max_D` plus half a cell diagonal, the edges every
  CV fold uses, and `binned` also keeps each point's distance sums, cell
  counts, and starting kernel means. A fold then builds its training-only
  bins and starting values from those rows, and lean CV gives the same
  results as CV from the cells, to rounding error. The extra summaries add
  12 bytes per point and bin, about 6% of the bins with 13 kernel means. Fits
  from envelope bins differ slightly from fits from observed bins. Lean
  inputs still cannot use `radius_grid`.

* `cross_validate_mixed()`, `cross_validate_field()`, and
  `cross_validate_clogit()` now also accept lean inputs prepared with
  `bin_domain = "envelope"`. Each fold builds its training-only bins and
  starting values from the stored rows, so the results equal those from
  inputs that keep their cells, to rounding error, and exactly when the lean
  inputs were prepared after `options(multiScaleR.fast_bins = FALSE)`. Lean
  inputs prepared with the default `bin_domain = "observed"`, and lean inputs
  with `radius_grid`, stop before any fold with a message that names the fix.

multiScaleR 1.1.0
-----------------

* Fixes from an integration audit that ran every post-fit function on real
  fits of each supported model class and backend. A new test,
  `test-integration-matrix.R`, now repeats that check: each combination of
  model and post-fit function must either work or refuse with a documented
  message.

* `coef()`, `fitted()`, `residuals()`, `nobs()`, `formula()`, `family()`,
  `deviance()`, and `df.residual()` now work on `multiScale_optim()` fits and
  read the model refitted at the estimated scales. `fitted(fit)` used to
  return the starting model, and the others returned `NULL` or failed.
  `logLik()`, `AIC()`, and `BIC()` now work too and count each estimated scale
  and shape parameter, so they match `aic_tab(AICc = FALSE)` and `bic_tab()`.
  On a `multiScale_bayes()` fit, `coef()`, `fitted()`, `residuals()`, `vcov()`,
  `logLik()`, and `diagnostics()` now stop with a pointer to the Bayesian
  tools, and `nobs()` returns the number of observations.

* `multiScale_optim()` now completes for `nlme::lme()` models, which failed
  after the search with "Expecting a single value". Wald scale limits use N
  minus the number of fixed coefficients as residual degrees of freedom.
  `summary()` and `plot()` now work for `amt::fit_clogit()` and
  `amt::fit_issf()` fits made with the default `refit` backend.

* `print()` and `summary()` now explain every scale reported without a
  standard error: `conditional_logit` fits point to `profile_sigma()`,
  `profile_glm` and `joint_nb2` fits name the withheld scales and the reasons
  under the scale table, and fits whose Hessian included a failed refit or
  could not be inverted now say so. Fits made through `do.call()` print a
  compact call instead of appearing to hang. `summary(fit, profile = TRUE)` on
  a fit with a declared `radius_grid` now warns and returns the summary
  instead of stopping. Printing the summary of a `profile_glm` negative
  binomial fit at the Poisson limit no longer fails inside `MASS` on the
  undefined theta standard error.

* `multiScale_optim()` now refits models fitted inside a function or
  `lapply()` with the formula in a local variable, such as a multi-species
  loop built with `reformulate()`. These fits used to fail after the whole
  search with "object 'form' not found". When a workspace object had the
  same name as the local formula, the refit silently used the workspace
  object and could fit a different model. The model's own formula
  environment is now used first.

* `multiScale_optim()` now checks once, before the search, that the model
  can be refitted. A fitting call that names an object that no longer
  exists, or a model whose raw inputs cannot be recovered (for example an
  `amt::fit_issf()` fit with `cos(ta_)` in its formula, or a Cox or `amt` fit
  made without `model = TRUE`), now stops at once and says what to change.

* Refitted models keep any raw training inputs that post-fit tools cannot
  otherwise recover. `plot_marginal_effects()`, `kernel_scale.raster()`, and
  raster `predict()` now work for `nlme::gls()` fits, for `clogit()` and
  `coxph()` fits made without `model = TRUE`, and for step-selection formulas
  with `cos(ta_)` or similar terms on both the `refit` and `conditional_logit`
  backends.

* A covariate used in both parts of a `pscl::zeroinfl()` or `pscl::hurdle()`
  model now gets one scale; these fits failed after the search. Cox models
  with `cluster()` terms now refit.

* `kernel_scale.raster(clamp = TRUE)` now works when a covariate enters the
  model only through a function such as `poly()`, `splines::ns()`, or `log()`,
  and `include_fixed = TRUE` now works for a fixed-radius metric used inside
  `poly()` or `log()`.

* A model fitted with the `offset =` argument (rather than `offset()` in the
  formula) no longer gets predictions that reuse its training offsets.
  `plot_marginal_effects()` holds the offset at its mean,
  `kernel_scale.raster()` adds an offset layer, and an offset that is not a
  data column gives a clear error.

* `kernel_scale.raster()` now warns when the default value 0 of a
  nonspatial covariate makes a formula term undefined, such as `log(sl_)`,
  which made every cell of the map 0 or infinite. Supply a value with
  `site_values`.

* `plot_marginal_effects()` now draws `colext()` fits (state component
  `psi`), accepts `type = "state"` for `gdistsamp()` and `gmultmix()` fits,
  warns instead of silently returning an empty list when the requested
  component has no covariates, and refuses penalized Cox (`frailty()`) fits
  with a clear message.

* Cross-validation: `cross_validate()`, `cross_validate_glm()`,
  `cross_validate_clogit()`, `cross_validate_mixed()`, `cross_validate_field()`,
  and `cross_validate_bayes()` now warn when they return a result with
  unscored folds, giving the number of failed folds and the first reasons
  recorded in `errors`. `cross_validate()` with the `profile_glm` or
  `joint_nb2` backend now stops before fitting any fold when the formula has
  an estimated hard radius, a weighted surface metric other than SQ, or a
  fixed kernel, and `cross_validate_clogit()` with `conditional_logit` stops
  before fitting when the kernel is not Gaussian or exponential or a
  predictor is a hard radius. `cross_validate()`, `cross_validate_glm()`, and
  `cross_validate_clogit()` now accept a tibble, such as `amt::random_steps()`
  output. A fold stopped by an estimated hard radius now suggests
  `optim_args = list(radius_grid = ...)`. `cv_tab()` and `select_cv()` now say
  when they receive one CV result or a fitted model instead of a named list,
  and `cross_validate_bayes()` names `bin_reference = "fixed"` when it refuses
  inputs prepared with `store_cell_data = FALSE`.

* Bayesian fits: parallel `multiScale_bayes()` fits on Windows now retry
  briefly when a worker file cannot be removed at once, instead of stopping
  with "Cannot clear Bayesian worker data". `diagnose_bayes_scales()` and
  `diagnose_bayes_probabilities()` now report that a `method = "prepare"`
  object has no posterior draws. `kernel_scale.raster()`, `profile_sigma()`,
  `prepare_prediction()`, and `scale_inference()` now point a Bayesian fit to
  `posterior_scales()`, `predict_scales()`, and `predict()`.

* `backend = "conditional_logit"` now accepts `coxph()` responses such as
  `Surv(rep(1, nrow(dat)), case)` and `Surv(one, case)`, not only a literal
  row count.

* Clearer messages: `kernel_scale.raster(match_buffer = TRUE)` names the
  failed requirement (missing CRS, longitude/latitude, or resolution) and
  shows how to assign a CRS; `kernel_scale.raster(fft = FALSE)` explains a
  kernel window larger than twice the raster and suggests `fft = TRUE`;
  `kernel_prep()` suggests `sigma =` when an estimated metric is constant at
  its starting scale; `aic_tab()` and `bic_tab()` name an empty list, a bare
  fit, or NULL elements; and refusals from `joint_mixed`, `joint_nb2`,
  `scale_inference()`, `response_field_geometry()`, and prediction of
  `pscl` and `unmarked` fits without a valid `type` or `component` name the
  failed condition and the valid values.

* `sim_dat_unmarked()` points now carry the raster's CRS, so `kernel_prep()`
  no longer warns about a missing CRS. Simulated values are unchanged.

* `kernel_prep()` now sets `min_D`, the lower bound of the sigma search in
  `multiScale_optim()`, to one cell width, as `kernel_prep_by_group()`
  already did. It used to take the distance between the first two cells
  extracted around the first point. When the top row of that buffer held a
  single cell, the second cell lay on the next row and `min_D` became several
  cells wide (for example 41 m with 10 m cells), so a fit could stop at a
  spurious lower bound with its standard error withheld. Inputs whose first
  two cells were neighbors in one row are unchanged.

* New experimental `multiScale_joint()` estimates scales of effect jointly
  across two or more independent data sets. Each data set is first fitted
  with the default refit backend of `multiScale_optim()`, so the data sets
  can use different model classes, for example Poisson counts and an
  `unmarked` occupancy model. A scale can be common to all data sets,
  separate for each, or common but seen through each data set's sampling
  footprint (`footprint_sd()`), and a landscape coefficient can be shared
  across data sets. Sites that data sets share can be named through
  `cluster` to report residual correlation and jackknife standard errors.
  The result gives profile-likelihood intervals, a likelihood-ratio test
  against separate scales, `logLik()` for `AIC()`, and one `multiScaleR` fit
  per data set for plots, marginal effects, and maps.

* New vignette, `vignette("v16-joint-data-sets", package = "multiScaleR")`,
  works through `multiScale_joint()` with three simulated surveys: a common
  scale and its test, surveys that share sites, a shared coefficient, and
  acoustic recorders with a sampling footprint.

* `multiScale_joint(scales = "footprint_scaled")` no longer stops at its
  starting values when a trial step would carry a data set's apparent scale
  past its `max_D`, and it now also starts `kappa` at 0, so it no longer ends
  below the common-scale fit that it nests. `anova()` of a common-scale fit
  against a `"footprint_scaled"` fit now treats `kappa = 0` as a boundary
  value, and the printed test against separate scales is no longer halved.
  Component fits in `$fits` now give follow-up advice at the joint scales.

* New experimental `predict_gdistremoval()` and `simulate_gdistremoval()`
  for `unmarked::gdistremoval()` models, alone or inside a `multiScaleR`
  fit. `predict_gdistremoval()` combines the fitted components into
  whole-survey detection, abundance and density (including structural zeros
  for zero-inflated models), and the expected count, for the fitted surveys
  or for a new frame or survey protocol. `simulate_gdistremoval()` draws new
  paired distance and removal histories. Both give each visit its own
  distance scale and use closed-form distance integrals for half-normal and
  exponential keys. In `unmarked` 1.5.2, `getP()`, `fitted()`, and
  `simulate()` apply the first visit's distance scale to every visit, and
  `simulate()` back-transforms the zero-inflation parameter with `exp()`.
  The distance-removal vignette shows both functions.

* `multiScale_optim()` fits of `unmarked` models are faster. Objective
  refits during the scale search now pass `se = FALSE` when the fitting
  function accepts it, which skips the coefficient Hessian that `unmarked`
  computes after its optimizer converges. Estimates and log-likelihoods are
  unchanged, and the final model keeps its original `se` setting. The
  `pcount()` example in the user guide and the `gdistremoval()` example in
  the distance-removal vignette now fit about 30% faster, with identical
  results. A custom `refit_fn` is unaffected.

* `summary(fit, profile = TRUE)` on a `conditional_logit` fit now warns and
  returns the ordinary summary with scale limits as `NA`, instead of stopping.
  Printed summaries of `conditional_logit` fits with a hard-radius covariate
  now point to `profile_sigma()` rather than to `summary(x, profile = TRUE)`.

* `kernel_scale.raster()` now adds the `strata()` choice-set ID of a
  `conditional_logit` fit as a constant layer holding a fitted ID. As a
  result, `terra::predict()` on the native model maps relative selection
  scores without `const` and without a warning about a categorical
  covariate. `site_values` can select any other fitted ID.

* `plot_marginal_effects()` no longer fails with "factor strata(...) has new
  level" for `conditional_logit` fits that combine optimized predictors with
  a transformed fixed predictor, such as `scale(dist_to_road)`. Effect curves
  and `kernel_scale.raster()` now take the choice-set ID from the fitted
  strata labels, so numeric IDs stay numeric and factor or character IDs keep
  every fitted level.

* The step-selection vignette shows how to map relative selection scores,
  including fits that started from `amt::fit_clogit()`.

* Scale standard errors are withheld one scale at a time. In 1.0.0 and 1.0.1,
  one scale at a search bound removed the standard errors and Wald limits of
  every scale. Under the default `refit` backend this also affected older
  saved fits when printed. Now only the bounded scale loses them. The other
  scales report Wald standard errors that hold the bounded scale fixed at its
  bound, and `summary()` says so. `profile_glm` and `joint_nb2` fits now drop
  a scale's standard error only when that scale fails a check: it sits at a
  bound, its log-scale SE exceeds one, or competing starts move it.

* `profile_glm` and `joint_nb2` joint uncertainty no longer stops at a scale
  on a search bound when the bound is the only failed check. `vcov(fit)` and
  `predict(fit, uncertainty = "joint")` now hold the bounded kernel
  parameters fixed at their bounds and let the other parameters vary. The
  bounded rows and columns of `vcov(fit)` are zero, and predictions name the
  held parameters in `conditional_on`. `summary()`, `print()`, and
  `diagnostics(fit)$profile_glm$joint_conditional_on` report them. These
  intervals are narrower than fully joint ones, so widen the search before
  relying on them. Fits with no bounded scale give the same results as
  before.

* `joint_mixed` fits now report a Wald standard error and log-scale Wald
  limits for each kernel scale, from the joint Hessian of the selected start.
  Before, every scale SE was `NA`. A scale loses its SE under the same
  per-scale checks as `profile_glm`, and every scale SE is withheld when the
  Hessian is not positive definite. `diagnostics(fit)$joint_mixed` gives the
  reason for each scale. In a simulation, 95% intervals held the true sigma in
  77% to 97% of interior fits, so treat them with caution. Coefficient and
  prediction uncertainty still condition on the selected scales.
  `joint_mixed` fits also now warn when an estimate approaches `max_D` and
  fill `next_run`, as the analytic GLM backends do, and
  `diagnostics(fit)$joint_mixed$triggered` is `TRUE` only when a scale SE is
  withheld.

* `summary(fit, profile = TRUE)` and `profile_sigma()` now work for
  `joint_mixed` fits instead of stopping with "Scale profiling is not
  validated for joint_mixed". Each profile point refits the native `glmmTMB`
  model with sigma held fixed, and with several scales the other scales are
  re-estimated as well. Limits follow the connected likelihood region around
  the estimate, and a limit at a search bound is labeled
  `"profile-bound-limited"`, as for `profile_glm` and `joint_nb2`. Every scale
  gets profile limits, even when its SE is withheld. In the same simulation,
  95% profile intervals held the true sigma in 842 of 900 data sets (89% to
  96% by scale and family), against 821 of 899 for Wald intervals.

* Kernel-weighted surface metrics (`surface_var(weighted = TRUE)` with
  `"sq"`, `"ssk"`, or `"sku"`) are now distance-binned when `kernel_prep()`
  uses `bin = TRUE`, the default, as kernel means are. Each cell's centered
  value powers are split between the two nearest distance nodes, so the
  approximation stays as small as that of a binned kernel mean. In a
  100-point example, refit searches ran in under a second instead of 53 to 91
  seconds. Estimated scales and likelihoods change slightly from the exact
  per-cell values. Set `bin = FALSE` to keep the exact evaluation. Weighted
  `"sa"`, `kernel = "fixed"`, the analytic backends, and `multiScale_bayes()`
  still evaluate weighted surface metrics from every cell.

multiScaleR 1.0.1
-----------------

* Fits that check memory before automatic differentiation, including some
  `multiScale_bayes()` fits, no longer stop with "Cannot detect RAM" on
  Windows machines where PowerShell is slow or blocked. multiScaleR now reads
  total RAM directly from the operating system and runs outside commands only
  as a fallback.

* CRAN's package check no longer runs the code in vignettes 2 to 15 or the
  77 slowest test files, so the check fits within CRAN's time limit. The
  built vignettes still show their full results, and GitHub Actions and
  `devtools::check()` still run every vignette and test.

multiScaleR 1.0.0
-----------------

multiScaleR 1.0.0 is the first release since 0.7.4. It adds Bayesian scale
estimation, new fitting backends, cross-validation that re-estimates scales,
and prediction tools, and it reorganizes the documentation.

Some new tools are experimental, so their arguments and results may change in
a later release without a deprecation period: `multiScale_bayes()`,
`scale_inference()`, the `profile_glm` backend and the `radius_grid` argument
of `multiScale_optim()`, predictions from the `joint_mixed` backend,
`cross_validate_bayes()`, `cross_validate_mixed()`, the count, binary, and
positive families of `cross_validate_field()`, and `diagnose_bayes_laplace()`.
Their help pages say so.

### New tools

* `multiScale_bayes()` estimates scales of effect in a Bayesian model, with
  shared, covariate-dependent, and partially pooled scales. Slice sampling
  needs no Stan toolchain. `posterior_scales()`, `predict_scales()`,
  `predict()`, and `simulate()` summarize and predict from a fit, and
  `check_bayes_setup()`, `simulate_bayes_prior()`, `diagnose_bayes_scales()`,
  and `diagnose_bayes_probabilities()` check the setup, priors, and chains.
  `diagnose_bayes_laplace()` checks a scale probability from a fast
  approximation.
* `multiScale_optim()` gains opt-in fitting backends: `profile_glm` and
  `joint_nb2` for GLM and negative binomial models, `joint_mixed` for glmmTMB
  random-intercept models, and `conditional_logit` for step-selection models
  fitted with `survival::clogit()` or `amt`. The default `refit` backend is
  unchanged.
* Cross-validation re-estimates the scales in every fold:
  `cross_validate()`, `cross_validate_glm()`, `cross_validate_clogit()`,
  `cross_validate_mixed()`, `cross_validate_field()`, and
  `cross_validate_bayes()`, with spatial and grouped folds from
  `spatial_cv_folds()` and `grouped_cv_folds()`, and comparisons with
  `cv_tab()` and `select_cv()`.
* `multiScale_optim(radius_grid = )` compares listed radii for landscape and
  surface metrics with a hard radius.
* `predict()` works on fitted objects at survey points, new points, and
  rasters, and `prepare_prediction()` stores prediction snapshots. Prediction
  and effect plots cover more model classes, including GAM and BAM, Cox and
  `clogit`, spaMM, lme4, glmmTMB, and `unmarked` models with factors and
  repeated site-year rows.
* glmmTMB spatial response fields can be fitted with the default backend and
  mapped with `response_field_geometry()`.
* Distance-removal (GDR) models from `unmarked` gain data checks and
  preparation (`validate_unmarked_data()`, `prepare_unmarked_data()`,
  `prepare_gdr_histories()`, `prepare_gdr_intervals()`,
  `expand_gdr_intervals()`), simulation (`sim_dat_gdr()`), and a spatial
  abundance field (`fit_gdr_response_field()`, `make_gdr_refitter()`,
  `gdr_start_values()`).
* `scale_inference()` examines the scale likelihood of single-kernel NB2
  models, with optional bootstrap calibration.
* Landscape and surface metrics at a fixed radius can enter analytic and
  Bayesian models as fixed predictors. `covariate_transform = "raw"` keeps
  optimized covariates in their own units with the default backend.
* `multiScale_optim()` warns when the default refit search returns its
  starting values, names the remedy, and records `start_stall` in
  `diagnostics()`.

### Changes that can affect existing scripts

* `plot_marginal_effects()` captions are off by default. Set
  `add_label = TRUE` to restore them.
* `pct_mx` clamping moves each limit by a share of the observed range, so
  projected values change when `pct_mx` is not 0.
* `kernel_dist()` and `plot_kernel()` take `shape` in place of `beta`.
  `beta` still works in this release, with a deprecation warning.
* `library(multiScaleR)` no longer attaches `sf`.
* Estimated fixed-kernel scales are reported as hard radii, without Hessian
  standard errors. Use `summary(fit, profile = TRUE)` for an interval.
* `multiScale_optim()` screens starting values by default for
  `kernel = "fixed"`, so fixed-kernel estimates can change. Set
  `start_strategy = "single"` to restore the old single start.
* CLUMPY follows the FRAGSTATS sign for dispersed classes, so it can be
  negative where it was positive.
* `sim_rast()` gives different layers for the same `user_seed`, because
  its fields are now simulated correctly.
* `kernel_scale.raster()` averages over the mapped cells near raster edges
  with the default `fft = TRUE`, as `kernel_prep()` does at survey points.
  In 0.7.4, a raster with no missing cells was smoothed as if the area beyond
  its edge held zeros, which pulled values toward zero. Smoothed layers and
  projected maps change within the kernel's reach of the edge.
* `kernel_scale.raster()` with `fft = FALSE` keeps missing source cells
  missing instead of filling them. With `na.rm = FALSE`, windows that extend
  beyond the raster edge return `NA`.
* `predict()` under the analytic backends stops on arguments it cannot use.
* The vignettes have new names.

### Bug fixes

* `multiScale_optim()` withholds Wald standard errors, and warns, when a
  refit failed at one of the points used to compute the Hessian. The failure
  penalty had produced standard errors near zero with no warning.
* `sim_dat()` counts the points of an `sf` object correctly, sets `max_D` for
  the `"expow"` kernel from each layer's sigma and shape, places points inside
  rasters whose extent does not start at the origin, and gives generated
  points the raster's coordinate reference system.
* Parallel `multiScale_optim()` runs stop their workers when worker setup
  fails or the run is interrupted, instead of leaving them running until R
  closes their connections.

### Documentation

* Fifteen vignettes in reading order: the quick start and user guide, then
  covariates and maps, fitting and evaluation, specialized models, and
  Bayesian estimation. They share one running example where the feature
  allows, and each explains how to read its output.
* Help pages organized into headed sections, new reference topics on
  kernels, fitting methods, predictions, and terms, pages describing each
  returned object, and runnable examples for every exported function.
* A package website, https://wpeterman.github.io/multiScaleR/, and a citation
  file. Binaries are available from R-universe,
  <https://wpeterman.r-universe.dev>.

multiScaleR 0.7.4
---------
* Marginal-effect plots for unmarked models recover predictor columns from
  component formulas, including factors and repeated site-year data. Numeric
  covariates are selected by name, categorical covariates retain their levels,
  and random effects are set to zero explicitly for conditional predictions.
* Parallel optimization now stops before screening or worker creation when the
  requested workers exceed the estimated RAM budget, with guidance for serial
  execution or eligible lean-mode inputs. RAM estimates include the binned
  summaries sent to workers. Unknown RAM estimates do not block execution.
* BREAKING REPORTING CHANGE: `kernel_dist()`, kernel plots, and the selected
  summary distance now default to the 2D radius containing the requested share
  of ideal untruncated planar kernel weight. Set `dimension = "1d"` to restore
  the original line-based definition. Fitted sigma values are unchanged.
* Summary `opt_dist` and `opt_distance` follow the selected dimension; use
  `opt_dist_1d` or `opt_dist_2d` for explicitly defined tables. Print methods
  show the selected definition first and retain the other for comparison.
* Kernel plots identify sigma, dimension, and radius or distance, and mark
  hard-radius covariates at their full buffer radius. Exponential-power 1D
  quantiles use the exact gamma formula, including long-tailed kernels.
* Simulation extents, projection windows, and stored optimization diagnostics
  retain their explicit 1D cutoff definitions.

multiScaleR 0.7.3
---------
* AIC, AICc, BIC, and sigma profiles count all free unmarked model parameters,
  including detection and variance components, using validated native metadata.
  Selection tables use explicit S4 likelihood dispatch; inconsistent metadata
  now raises an error instead of counting predictor names. AICc tables reject
  insufficient sample sizes, while profiles retain NA for undefined AICc.
* Clarify installation guidance and standardize terminology in help files and
  vignettes. Model-selection examples use bundled data with adequate sample size.

multiScaleR 0.7.2
---------
* `join_by` now preserves unmarked response and site-covariate row alignment,
  validates site keys, and rejects mismatched rows instead of recycling values.
* Optimization supports unmarked fits with component formula lists, including
  tested `pcountOpen()` and `colext()` workflows with static site covariates.
* Refit checks and sample-size diagnostics account for repeated and removed
  unmarked sites. Documentation and tests cover multi-year site mapping.

multiScaleR 0.7.1
---------
* `kernel_prep_by_group()` prepares pooled model inputs from aligned annual or
  other group-specific rasters, with shared distance bins and pooled scaling.
* Adjacency metric projection now works on non-square rasters. Optimization
  rejects candidate scales that would change the fitted sample and reports
  when the starting model already excluded prepared observations.
* Hard-radius metrics display radius rather than sigma and omit invalid
  Hessian standard errors and Wald intervals; profile intervals remain
  available on request. Profiling reports refit failures instead of returning
  an all-penalty likelihood profile.
* Raster projection supplies input layers for model offsets and accepts
  scenario values through `offset_values`. Model selection includes ancillary
  likelihood parameters such as negative-binomial dispersion in its count.
* `plot_marginal_effects()` holds offset-only variables at their sample mean
  for prediction without drawing misleading effect panels for them.
* Preparation and optimization stop early with rename guidance when a raster
  layer, derived covariate, or model predictor is named `x`, which is reserved
  for internal coordinates.
* `kernel_prep()` extracts raster cells in batches of 25 points to reduce
  temporary extraction memory while preserving point order and results.
* `kernel_dist()` gains `dimension = "2d"`, the radius of a circle holding
  `prob` of an ideal, untruncated planar kernel's weight. For a Gaussian kernel
  at 90%, it is about 2.15 sigma, versus 1.65 sigma along a line. `summary()`
  and `print()` report both distances, and `summary()` returns the planar table
  as `opt_dist_2d`;
  `opt_dist` and the `kernel_dist()` default are unchanged.

multiScaleR 0.7.0
---------
* CRAN resubmission: reduce Windows incoming check time by loading cached
  vignette objects for slow fitted-model summaries and plots. The calls used to
  regenerate those objects remain visible in the vignettes, and the cache can be
  rebuilt with `data-raw/generate_vignette_cache.R`.
* Vignettes are self-contained for CRAN rebuilds. The main guide uses package
  data and bundled example objects rather than downloading precomputed objects
  from GitHub during vignette setup.
* `profile_sigma()` is faster when profiling models with multiple expensive
  covariates. Along the profile grid only the profiled covariate's sigma
  changes, so the kernel-weighted columns of the other covariates are now
  computed once and reused, and only the profiled covariate is re-evaluated at
  each grid point. The reproducible benchmark in
  `tools/benchmarks/profile_sigma_covariate_reuse_benchmark.R` checks that the
  profile values match the legacy full-recompute loop before timing. On the
  local benchmark, the current path was 2.61x faster for four landscape metrics
  and 2.40x faster for four weighted surface metrics.
* Internal: the covariate-weighting step of `kernel_scale_fn()` is factored into
  `.msr_kernel_cov_w()` (which can compute a single covariate column), and the
  objective accepts a precomputed covariate matrix via a new `cov_w` argument.
  Behavior of the optimizer and the profile-likelihood intervals is unchanged.
* `kernel_prep()` and scale profiling now provide metric-specific guidance when
  fragile landscape metrics cannot be scaled because the derived covariate is
  all `NA` or has zero variance. The messages call out the common failure modes
  for `iji`, `siei`, and `msiei`, and the landscape-metric documentation now
  recommends prescreening these metrics before optimizing their scales.

multiScaleR 0.6.36
---------
* `landscape_var()` gains nine categorical metrics, all reproducing the values
  returned by the `landscapemetrics` package (FRAGSTATS conventions) for both the
  fixed-buffer path and the FFT raster projection.
* Configuration: `"iji"` (interspersion and juxtaposition), the evenness of the
  adjacencies among different classes. Like contagion, it is built from the
  per-window class-pair co-occurrence matrix that already powers `"contag"`, so
  it adds no extra convolutions.
* Information theory (Nowosad & Stepinski 2019): `"ent"` (marginal entropy),
  `"condent"` (conditional entropy), `"joinent"` (joint entropy), `"mutinf"`
  (mutual information), and `"relmutinf"` (relative mutual information). These
  separate composition from configuration, which the diversity and contagion
  metrics confound. The `base` argument now sets the logarithm base for these
  entropies as well as the diversity metrics; set `base = 2` for bits, matching
  `landscapemetrics`. The ratio metrics (`"relmutinf"`, `"iji"`) are unaffected
  by `base`.
* Class-level metrics, supplied through a new `class` argument naming the focal
  class: `"clumpy"` (clumpiness index, -1 to 1), `"pland"` (percentage of
  landscape), and `"ca"` (class area in hectares). `class` is required for these
  three metrics and is not accepted for any other metric.
* The landscape-metric vignette gains tables for the new families and a worked
  example contrasting composition (`"ent"`) with configuration (`"mutinf"`,
  `"clumpy"`).

multiScaleR 0.6.35
---------
* `surface_var()` gains the `"sdr"` metric (surface area ratio): the percentage
  by which the true 3D surface area of the neighborhood exceeds its flat
  projected area. It behaves as a continuous edge-density analog and uses the
  same quad triangulation as `geodiv::surface_area()`. Unlike `geodiv::sdr()`,
  which rescales the surface to a unit range and is dimensionless, multiScaleR
  computes `"sdr"` in physical units (real elevation values and the real cell
  size), so a tilted plane of slope `s` returns `(sqrt(1 + s^2) - 1) * 100`.
  The physical definition is the interpretable one for terrain and, unlike the
  rescaled version, is FFT-projectable.
* `"sdr"` joins `"sdq"` as a neighbor-based surface metric (it caches raster
  cell IDs and its projection matches point extraction to a small boundary
  tolerance). Kernel weighting is not offered for the slope/area family.

multiScaleR 0.6.34
---------
* `surface_var()` gains a `weighted` argument. With `weighted = TRUE`, the
  distribution metrics (`"sa"`, `"sq"`, `"ssk"`, `"sku"`) are computed as
  kernel-weighted moments: each cell is weighted by the model's distance kernel
  (gaussian, exp, or expow) and the optimized parameter is the kernel scale
  (sigma) rather than a hard neighborhood radius. Because the weights vary
  smoothly with sigma, the likelihood is smooth in the scale parameter, so
  `multiScale_optim()` estimates the scale of effect of heterogeneity with a
  standard error, exactly as it does for a kernel-weighted mean. The default
  (`weighted = FALSE`) is unchanged.
* Weighted surface metrics are supported with every kernel, including
  `"expow"`, since they use the kernel (and its shape). Weighting is not
  available for the slope metric `"sdq"`, and the scale is always optimized
  (no fixed `radius`).
* Projection of weighted `"sq"`, `"ssk"`, and `"sku"` uses kernel-weighted FFT
  power sums; weighted `"sa"` uses the compiled focal pass, now generalized to
  accept per-cell weights (a 0/1 mask reproduces the unweighted result exactly).
* Added a vignette section contrasting hard-radius and kernel-weighted
  roughness.

multiScaleR 0.6.33
---------
* `surface_var()` gains three metrics: `"ssk"` (skewness) and `"sku"`
  (excess kurtosis), which describe the shape of the neighborhood value
  distribution, and `"sdq"` (root mean square slope), which describes local
  gradient steepness or ruggedness. With `"sa"` and `"sq"` this completes the
  dispersion, distribution-shape, and slope families of gradient surface
  metrics. `"ssk"` and `"sku"` match `geodiv`'s adjusted-skewness and
  excess-kurtosis defaults; `"sdq"` matches `geodiv::sdq()` after accounting
  for cell resolution (multiScaleR reports a true slope, dividing the gradient
  by the cell size).
* Raster projection of `"ssk"`, `"sku"`, and `"sdq"` uses FFT convolution. The
  moment projections center on the global raster mean first to avoid
  floating-point cancellation in the third and fourth power sums. Like the
  landscape edge metrics, `"sdq"` caches raster cell IDs and its projection
  agrees with point extraction to within a small boundary tolerance.
* Added the `surface_metric_covariates` vignette section demonstrating the
  shape and slope surfaces.

multiScaleR 0.6.32
---------
* Added `surface_var()`, a new covariate specification for continuous surface
  texture metrics, alongside the existing `kernel_var()` and `landscape_var()`.
  Two metrics are supported in this release: `"sa"` (average roughness, the mean
  absolute deviation from the neighborhood mean) and `"sq"` (root mean square
  roughness, the sample standard deviation of the neighborhood values). Both
  definitions match the `geodiv` package. These metrics summarize
  within-neighborhood heterogeneity of a continuous raster (elevation, NDVI,
  canopy height, temperature, and similar surfaces) rather than its mean, so
  they complement `kernel_var()`. The buffer radius can be fixed or optimized,
  and the covariates flow through `kernel_prep()`, `multiScale_optim()`, and
  `kernel_scale.raster()` exactly like landscape metrics.
* `surface_var()` projections in `kernel_scale.raster()` compute `"sq"` with
  fast Fourier transform (FFT) convolution and `"sa"` with an exact masked focal
  pass. Average roughness has no closed-form FFT decomposition, so `"sa"` is
  projected with a compiled focal routine (`surface_sa_focal_cpp`) rather than
  an R closure; this is exact and roughly twice as fast as the equivalent
  `terra::focal()` call in benchmarks. Surface metrics require a continuous
  raster with square cells.
* Added `geodiv` to `Suggests`; the surface-metric tests use it as a validation
  oracle and are skipped when it is not installed.
* Added the `surface_metric_covariates` vignette, which walks through defining,
  fitting, optimizing, and projecting surface texture covariates and how to
  interpret roughness at different scales.

multiScaleR 0.6.31
---------
* `multiScale_optim()` no longer queries system RAM on every call. The
  `next_run` recommendation previously invoked `estimate_multiscale_ram()` at
  the end of each fit, which shelled out to an external process (PowerShell on
  Windows) and rebuilt the optimization context; under load this could make
  `multiScale_optim()` appear to hang after the optimization had finished. The
  parallel worker-count suggestion is now obtained only on demand by calling
  `estimate_multiscale_ram()` directly. `next_run$n_cores` is now `NULL`.
  `estimate_multiscale_ram()`'s own RAM query is also bounded by a 5-second
  timeout so it degrades to `NA` instead of blocking.
* `kernel_prep()` now precomputes distance-binned summaries of kernel-weighted
  covariates (`bin = TRUE`, `nbins = 256` by default). `multiScale_optim()`,
  `profile_sigma()`, and the screened-start path evaluate kernel covariates from
  these summaries in O(nbins) per point instead of iterating every buffer cell
  on each optimizer evaluation. The per-evaluation cost becomes independent of
  `max_D`, making optimization roughly 10-80x faster in benchmarks (the speedup
  grows with the number of points and the buffer size), while recovering sigma
  to within ~1e-5 (relative) of the exact per-cell result. Set `bin = FALSE` to
  force the exact path.
* Added a "lean" storage mode (`kernel_prep(store_cell_data = FALSE)`) that
  drops the per-cell `d_list`/`raw_cov` data when every covariate is
  kernel-type, retaining only the binned summaries. This reduces the
  `multiScaleR_data` memory footprint by roughly 30-40x in benchmarks and is
  sufficient to optimize, profile, and refit. Cell-level data are retained
  automatically when landscape-metric covariates are present.
* `estimate_multiscale_ram()` and `print.multiScaleR_data()` now report binned
  summary sizes and handle lean inputs.
* `kernel_prep()` now stores each point's extracted cell values as a dense or
  sparse matrix, whichever is smaller (continuous and categorical layers store
  dense; low-prevalence binary layers stay sparse), so `raw_cov` memory is never
  worse than before and is ~1.5x smaller for continuous rasters. `scale_type()`
  evaluates dense values in vectorized R, matching the compiled sparse path to
  machine precision while avoiding per-cell sparse random access; this speeds up
  the exact (`bin = FALSE`) per-cell weighting and removes the repeated
  sparse-to-dense conversion in the landscape-metric path. (One-time
  `kernel_prep()` and landscape optimization wall-clock change little, as those
  are dominated by raster extraction and the C++ metric computation
  respectively.)
* Landscape-metric optimization is ~3.4-4.2x faster: the source raster's
  categorical encoding is validated once in `kernel_prep()` instead of being
  re-scanned (with a per-call `unique()` class detection) on every optimizer
  evaluation. Optimized radii are unchanged. Direct calls to the landscape
  metric helpers still validate by default.
* Hardware detection (physical/logical cores and total system RAM) is now
  memoized, so `multiScale_optim()` no longer spawns a PowerShell process to
  query RAM on every call when populating its parallel-worker recommendation.

multiScaleR 0.6.30
---------
* Added `estimate_multiscale_ram()` to report `kernel_prep()` memory use,
  conservative parallel RAM budgets, and recommended worker counts based on
  available RAM and physical CPU cores while reserving two cores
* Added a preflight warning in `multiScale_optim()` when requested parallel
  workers exceed the RAM-based budget estimated for the current `kernel_prep()`
  payload

multiScaleR 0.6.29
---------
* Added aggregation index (`ai`) as a supported `landscape_var()` metric,
  including fixed-buffer, optimized-radius, and FFT raster projection paths
  with accuracy checks against `landscapemetrics`
* Hardened `summary.multiScaleR()` argument handling so optional arguments
  such as `prob` and `profile` are validated consistently
* Clarified screened-start documentation for `n_cores` and Windows PSOCK
  behavior, and added real-worker regression coverage

multiScaleR 0.6.28
---------
* Parallelized short screened-start optimization attempts in
  `multiScale_optim()` using the same `n_cores` allocation as the main
  optimization when `start_strategy = "screen"`
* Added a serial fallback path if parallel screening fails, and added
  regression coverage for core allocation behavior in screening

multiScaleR 0.6.27
---------
* Expanded the landscape metric vignette workflow with release-ready examples,
  including fixed-radius metric projection guidance
* Added optional parallel covariate profiling in `profile_sigma()` via
  `n_cores` and documented practical core-selection guidance in vignettes
* Added regression coverage for standalone fixed-radius landscape metric
  projection and serial-versus-parallel sigma profile parity

multiScaleR 0.6.26
---------
* Refined optimization diagnostics and next-run restart messaging in
  `multiScale_optim()` documentation and tests
* Updated vignette guidance for iterative optimization workflows

multiScaleR 0.6.25
---------
* Added `next_run` recommendations to `multiScale_optim()` output with
  follow-up starting values and a diagnostic-informed `max_D` suggestion
* Suppressed benign package attach warnings in marginal-effect and PSOCK
  helper fallback loads so local checks do not fail on R patch-version
  mismatches alone

multiScaleR 0.6.24
---------
* Corrected `aic_tab()` roxygen registration so package checks generate the
  proper help alias and no longer warn about missing documentation entries

multiScaleR 0.6.23
---------
* Added a regression test that asserts the package's expected public exports
  remain available in the installed namespace

multiScaleR 0.6.22
---------
* Restored missing exports for model-selection and simulation helpers used in
  package vignettes, including `aic_tab()`, `bic_tab()`, `sim_rast()`,
  `sim_dat()`, and `sim_dat_unmarked()`

multiScaleR 0.6.21
---------
* Added an opt-in screened start strategy for `multiScale_optim()` that scouts
  sigma values with log-spaced prescreening and short serial screening runs
  before a single full optimization

multiScaleR 0.6.20
---------
* Hardened `plot_marginal_effects()` for wrapped/nested fitted models such as
  `amt::fit_clogit()`-style objects
* Added regression coverage for marginal effect plots built from nested
  `clogit` analysis models

multiScaleR 0.6.19
---------
* Counted one optimized parameter per fitted `sigma`/shape term in `aic_tab()`,
  `bic_tab()`, and `profile_sigma()` AICc calculations
* Rejected AIC/BIC comparisons when models use different observation sets,
  even if the sample sizes match
* Propagated `.libPaths()` and `R_LIBS*` settings to PSOCK workers for more
  reliable project-local parallel optimization on Windows
* Added an `opt_distance` summary alias alongside the existing `opt_dist`

multiScaleR 0.6.18
---------
* Reconciled the merged landscape metric branch with a projection fix for
  fitted models that use only a subset of cached raster covariates
* Added regression coverage for `kernel_scale.raster()` when stored
  `scale_vars` include unused source layers

multiScaleR 0.6.17
---------
* Added a landscape metric covariates vignette demonstrating explicit
  `msr_vars()` specifications with 100 spatial sample points
* Linked the quick-start guide to the landscape metric covariate workflow

multiScaleR 0.6.16
---------
* Added `msr_vars()`, `kernel_var()`, and `landscape_var()` specifications for
  explicit derived raster covariates
* Allowed multiple covariate transformations, such as kernel means and fixed
  landscape metrics, to be derived from the same source raster layer
* Added exploratory raster projection support for specified landscape metric
  covariates

multiScaleR 0.6.15
---------
* Added internal fixed-buffer SHDI helpers for exploratory landscape metric support
* Added FFT-based SHDI raster projection prototype and reference tests
* Added internal fixed-buffer and FFT projection prototypes for edge density
* Expanded exploratory landscape metric helpers to composition/diversity, total edge,
  landscape shape, percentage-like-adjacency, and contagion metrics
* Added compiled fixed-buffer metric primitives to improve repeated point-level
  landscape metric calculations
* Added FFT raster projection support for exploratory landscape shape index
  calculations

multiScaleR 0.6.14
---------
* Improved model-data, predictor, and log-likelihood handling for wrapped model objects
* Added regression coverage for nested `clogit` wrappers in serial and PSOCK optimization
* Avoided recoverable model-data warnings in marginal effect plots

multiScaleR 0.6.13
---------
* Added a Windows R-devel compatibility shim for Rcpp header compilation

multiScaleR 0.6.12
---------
* Forced C++17 compilation for compatibility with CRAN Windows R-devel checks

multiScaleR 0.6.11
---------
* Fixed PSOCK optimization for unqualified model calls such as `glm.nb()` after `library(MASS)`

multiScaleR 0.6.10
---------
* Preserved original sparse kernel dot-product behavior for complete raster layers
* Preserved point row identities across `kernel_prep()` outputs used during optimization
* Ensured PSOCK workers use the same multiScaleR code as the main R session
* Fixed complete-case row alignment when fitted model frames retain original row names

multiScaleR 0.6.8
---------
* Added linear and user-specified sigma grids to `profile_sigma()`

multiScaleR 0.6.7
---------
* Fixed singular-Hessian fallback SE values to remain numeric
* Excluded missing raster cells from sparse kernel weighted averages

multiScaleR 0.6.6
---------
* Added an optional custom refit hook for model classes that cannot use default model updates
* Improved internal model refitting and log-likelihood dispatch for broader model support

multiScaleR 0.6.5
---------
* Added structured optimization diagnostics and a `diagnostics()` accessor
* Fixed complete-case alignment in multiscale optimization inputs
* Updated vignettes and restored `multiScale_optim()` export handling

multiScaleR 0.6.4
---------
* Added sigma profiling and plot methods
* Expanded plotting tests and updated vignettes
* Streamlined GitHub Actions checks on direct pushes

multiScaleR 0.6.3
---------
* Made profile-likelihood CIs optional in `summary`
* Updated vignettes and compressed example data

multiScaleR 0.6.2
---------
* Expanded test coverage
* Improved error messaging

multiScaleR 0.6.1
---------
* Fixed test error

multiScaleR 0.6.0
---------
* Added unit testing

multiScaleR 0.5.0
---------
* Updated handling of edge and NA values in `kernel_scale.raster`
* Updated `kernel_scale.raster` to create 'dummy' layers for site effect variables
* Added vignette on spatial projections
* Submitted to CRAN

multiScaleR 0.4.6
---------
* Updated handling of mixed effects models
* Updated error handling

multiScaleR 0.4.5
---------
* Added `verbose` argument to functions to optionally supress console printing
* Made updates for CRAN checks

multiScaleR 0.4.4
---------
* Updated `kernel_scale.raster` documentation and clamping defaults

multiScaleR 0.4.3
---------
* Updated handling of zero-infalted models in `plot_marginal_effects`

multiScaleR 0.4.2
---------
* Update dependencies to pass CRAN checks
* Added hex sticker
* Added `rhub.yaml`
* Updated to pass CRAN checks

multiScaleR 0.4.1-2
---------
* Updated vignette to demonstrate fitting of zero-inflated model

multiScaleR 0.4.1-1
---------
* Updated `aic_tab` and `bic_tab` to properly check model types.
* Fixed bug in `kernel_scale.raster`

multiScaleR 0.4.1-0
---------
* Updated calculation of cumulative distance
* Added marginal effects plot function `plot_marginal_effect`
* Updated `kernel_scale.raster`

multiScaleR 0.4.0-1
---------
* Updated `sim_rast` for efficiency. Uses custom fft

multiScaleR 0.4.0-0
---------
* Incorporated scaling & centering `kernel_scale.raster`
* `scale_opt` is now deprecated in `kernel_scale.raster`; replaced with `multiScaleR` argument.
* Updated package data file structure
* Passes CRAN checks

multiScaleR 0.3.1-4
---------
* Updates to better generalize across model classes

multiScaleR 0.3.1-3
---------
* Updated parallel processing handling to generalize use across model classes

multiScaleR 0.3.1-2
---------
* Updated default `pct_wt` from 0.95 to 0.975 when smoothing raster layers
* Fixed kernel_scale.raster error handling

multiScaleR 0.3.1-1
---------
* Fixed bug in raster smoothing
* Added na.rm argument

multiScaleR 0.3.1-0
---------
* Implemented fft smoothing of rasters
* Removed NLMR and RandomFields dependencies

multiScaleR 0.3.0-5
---------
* Fixed bug causing optimization failure if only a single spatial covariate was used.

multiScaleR 0.3.0-4
---------
* Updated documentation and created a PSOCK variable to force PSOCK cluster when using unix

multiScaleR 0.3.0-3
---------
* Updated variable checks of `multiScale_optim`
* Removed use of `method` and `opt_parallel` variables. Method is always 'L-BFGS-B` and if cores > 1 is specified, parallelization is implicit.

multiScaleR 0.3.0-2
---------
* Uses sparse matrices for reduced memory demands

multiScaleR 0.3.0-1
---------
* Updated kernel density functions to c++ for speed

multiScaleR 0.2.0-8
---------
* Updated parallelization to use forking when operating on a Unix OS
* Updated DESCRIPTION file to reflect necessary dependencies

multiScaleR 0.2.0-7
---------
* Updated simulation function to create repeat sampling data
* Updated vignette to demonstrate use of `multiScaleR` with `unmarked`.

multiScaleR 0.2.0-6
---------
* Bug fixes
* Added 'join_by' command when optimizing `unmarked` models with stacked data formats

multiScaleR 0.2.0-3
---------
* Updated error handling across core functions

multiScaleR 0.2.0-2
---------
* Fixed bug preventing optimization using unmarked models

multiScaleR 0.2.0-1
---------
* Modified formatting of vignette document

multiScaleR 0.2.0
---------
* Modified `multiScaleR_optim` to reduce size of final optimized object.
* Completed vignette: use 'build_vignettes = TRUE' when installing
* Updated code to accomodate lme4 and other model classes supported by `insight` package.

multiScaleR 0.1.5
---------
* Updated plot function to show 95% confidence interval of scale of effect distance
* Updated summary function to report mean and 95% scale of effect distance
* Updated example data included with package to demonstrate more extensive use of package
* Future addition -- A vignette demonstrating the use of the package

multiScaleR 0.1.4
---------
* Cleaned code
* Added documentation and examples to `multiScale_optim`

multiScaleR 0.1.3
---------
* Corrected issue with distance weighting function
* Updated how parameters are scaled

multiScaleR 0.1.2
---------
* Fixed bug in optimization function


multiScaleR 0.1.1
---------
* Fixed trap that was causing optimization with 'fixed' and 'expow' to fail
* Updated plot and kernel_dist functions


multiScaleR 0.1.0
---------
* Initial commit. Bugs and issues present, needed for class
