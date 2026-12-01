#' Confidence Limits That Include Scale Uncertainty
#'
#' Computes confidence limits for the expected response, or the linear
#' predictor, that let the kernel scales (sigma) vary over every value the
#' data support, along with the regression coefficients. The limits from
#' `predict(fit, uncertainty = "conditional")` treat the estimated scales as
#' known, so they are too narrow when the scale of effect is uncertain. This
#' function is experimental, and its arguments and output may change.
#'
#' @param object A fitted `multiScaleR` object from [multiScale_optim()] with
#'   the default `"refit"` backend or the `"profile_glm"` or `"joint_nb2"`
#'   backend. Fits from the `"conditional_logit"` and `"joint_mixed"`
#'   backends, results of [multiScale_joint()], Bayesian fits from
#'   [multiScale_bayes()], `unmarked` models, and quasi families (which have no
#'   likelihood) are refused with a message that says why.
#' @param newdata Where to predict. One of:
#'   * `NULL` (the default), with `kernel_inputs = NULL`, for the rows used to
#'     fit the model.
#'   * A data frame of new rows, supplied together with `kernel_inputs`, under
#'     the rules of [predict.multiScaleR()]: it holds every non-spatial
#'     variable in the model formula, and its row names match the point IDs in
#'     `kernel_inputs`.
#'   * A `SpatRaster` of the source layers, the layers you would pass to
#'     [kernel_scale.raster()] rather than its output, to map every cell. See
#'     "Predict across a raster".
#' @param kernel_inputs A `multiScaleR_data` object from [kernel_prep()] for
#'   the points in `newdata`, prepared with the fitted kernel, covariates, and
#'   `max_D` (and `bin = TRUE` for the analytic backends). Leave it `NULL` for
#'   the fitted rows or a raster. Default `NULL`.
#' @param profile Optional `sigma_profile` object from [profile_sigma()] with
#'   `method = "profile"`, computed from the same fit at the same `level`.
#'   Supply it to reuse a profile you already have. With the default `NULL`,
#'   the function computes
#'   `profile_sigma(object, method = "profile", refine = TRUE, level = level)`.
#'   Leave it `NULL` for a fit with a hard-radius covariate (see "Hard radii").
#' @param scales Character. Which sigma vectors to search. `"auto"` (the
#'   default) uses `"grid"` for one or two smooth scales and `"univariate"`
#'   for three or more. `"grid"` searches a grid over the region the smooth
#'   scales support jointly, for one or two scales. `"univariate"` uses only
#'   the supported points of each scale's own profile, which is faster but
#'   approximate with two or more scales. See "Which sigma vectors are
#'   searched".
#' @param level Number between 0 and 1. Confidence level of the pointwise
#'   limits: each row's interval aims to cover that row's expected response
#'   with this probability. Default `0.95`. A supplied `profile` must have the
#'   same level.
#' @param type `"response"` (the default) for the expected response, or
#'   `"link"` for the linear predictor. Limits are computed on the link scale
#'   and transformed with the inverse link, so response limits need not be
#'   symmetric around `fit`. `"response"` needs a model whose expected response
#'   is the inverse link of its linear predictor. Use `"link"` for
#'   zero-inflated, hurdle, and Cox models.
#' @param grid_points Positive integer, at least 5. Number of log-spaced sigma
#'   values along each axis of the grid. Default `NULL`: 41 for one smooth
#'   scale and 21 for two. A larger value searches more finely at the cost of
#'   more refits.
#' @param n_cores Optional positive integer. Number of PSOCK workers for the
#'   predictions at the supported sigma vectors, on every backend, and for the
#'   profile and the grid search on the default refit backend (the analytic
#'   backends profile serially). Workers pay off for maps and for slow
#'   models, because starting them takes several seconds. Each worker
#'   receives the fit and the prediction data once, every sigma vector is
#'   fitted from the estimate, and the limits are minima and maxima, so the
#'   result does not depend on the number of workers. Default `NULL`
#'   (serial).
#' @param max_vectors Optional positive integer, at least 2. A cap on the
#'   number of supported sigma vectors whose predictions enter the limits.
#'   When more are supported, the estimate and a spread-out subset are kept,
#'   chosen by farthest-point sampling on log sigma, which drops near
#'   duplicates. The limits can then be slightly narrower, and the `thinned`
#'   attribute records the counts. It matters most for maps: in tests with two
#'   scales and about 1,000 supported vectors, keeping 200 moved the limits
#'   at new points by at most 1.4% of the conditional interval width (0.2% on
#'   average). Default `NULL` (no cap).
#' @param raster_args A named list of controls for a raster `newdata`.
#'   `clamp`, `pct_mx`, `fft`, `site_values`, `offset_values`, and
#'   `include_fixed` go to [kernel_scale.raster()] at every sigma vector, and
#'   `filename`, `overwrite`, and `wopt` go to [terra::writeRaster()] for the
#'   finished map. Default `list()`.
#' @param verbose Logical. Print progress messages, and for a raster the
#'   number of sigma vectors and an estimated time before mapping them.
#'   Default `TRUE`.
#' @param ... Further prediction controls passed to [predict.multiScaleR()]
#'   at every sigma vector, such as `include_fixed`, `join_by`, or
#'   `native_args`.
#'
#' @return A data frame with one row per prediction row, named by row ID, and
#'   these columns, all on the scale of `type`:
#'   * `fit`: the prediction at the estimated scales, as
#'     `predict(object, type = type)` returns it.
#'   * `lower`, `upper`: the confidence limits that include scale
#'     uncertainty. They always contain the conditional limits.
#'   * `lower_conditional`, `upper_conditional`: the limits that hold every
#'     scale at its estimate, the link-scale Wald interval
#'     `eta +/- z * SE` (z = 1.96 for 95%) transformed like `lower` and
#'     `upper`. For the analytic backends they equal
#'     `predict(object, interval = "confidence", uncertainty = "conditional")`.
#'   * `lower_sigma_<covariate>`, `upper_sigma_<covariate>`: for each smooth
#'     scale, the range of the prediction along that scale's own profile, with
#'     the other scales and the coefficients at their best values for each
#'     sigma. They show how far one scale alone moves the prediction. They
#'     leave out coefficient uncertainty, so they are not confidence limits.
#'
#'   The data frame also carries these attributes:
#'   * `vectors`: a data frame with one row per supported sigma vector that
#'     entered the limits. It holds each covariate's sigma (map units), the
#'     shape (`shape_<covariate>`) for `kernel = "expow"`, `LL` (the
#'     log-likelihood with the coefficients refit), `budget` (`LL` minus the
#'     cutoff), `multiplier` (`sqrt(2 * budget)`, the number of standard
#'     errors that vector adds on each side of its prediction), and `source`
#'     (`"estimate"`, `"profile"`, `"grid"`, or `"refine"`).
#'   * `open_at_bound`: a data frame with columns `covariate`, `lower`, and
#'     `upper`, `TRUE` where the supported scales reach `min_D` or `max_D`.
#'   * `conditional_on`: the hard-radius covariates held at their estimates,
#'     an empty character vector when there are none.
#'   * `zero_effect_supported`: named logical vector, `TRUE` for a smooth
#'     covariate whose model without that covariate lies above the cutoff, so
#'     the data do not locate its scale (see "Zero-effect check" in
#'     [profile_sigma()]).
#'   * `level`, `type`, `cutoff` (the log-likelihood cutoff), `construction`
#'     (`"prediction_profile_union"`), `parameter_set` (`"grid"`,
#'     `"univariate"`, or `"estimate"` when every scale is a hard radius),
#'     `approximate` (`TRUE` for a univariate union with two or more smooth
#'     scales), and `thinned` (`NULL`, or the numbers of supported and kept
#'     vectors under `max_vectors`).
#'   * `prediction_contract`: a [prediction_contract] that records the
#'     quantity, the treatment of the scales (`"profile_wise_union"`), and what
#'     the limits leave out, including observation noise.
#'
#'   For a `SpatRaster` `newdata`, the result is a `SpatRaster` on the grid of
#'   `newdata` with layers `fit`, `lower`, and `upper`, on the scale of
#'   `type`, carrying the same attributes. The conditional limits and the
#'   sigma-only ranges are not mapped.
#'
#' @details
#' # How the limits are computed
#'
#' A kernel scale changes every kernel-weighted covariate, so it changes the
#' prediction. `profile_predict()` refits the model at many sigma vectors (one
#' sigma per optimized covariate), with the coefficients, and any shape or
#' dispersion parameter, at their best values for that vector. Each refit
#' gives a log-likelihood `LL_k`, a link-scale prediction `eta_k`, and its
#' standard error `se_k` with that sigma vector held fixed.
#'
#' The cutoff is `c = LL_max - qchisq(level, 1) / 2`, which lies 1.92
#' log-likelihood units below the best fit for 95%. `LL_max` is the highest
#' log-likelihood found by the fit, the profile, or the grid. A sigma vector
#' with `LL_k >= c` is supported. At a supported vector, only coefficient
#' values whose likelihood stays above `c` count, which leaves a budget of
#' `LL_k - c` log-likelihood units. Under a quadratic approximation in the
#' coefficients, those values move the link prediction by at most
#' `sqrt(2 * (LL_k - c)) * se_k`. The limits are the union, over every
#' supported vector, of `eta_k - sqrt(2 * (LL_k - c)) * se_k` to
#' `eta_k + sqrt(2 * (LL_k - c)) * se_k`, transformed with the inverse link
#' for `type = "response"`.
#'
#' At the estimate the budget is the full 1.92 units, the multiplier is
#' `sqrt(qchisq(level, 1))` (1.96 for 95%), and that vector contributes
#' exactly the conditional limits. At the edge of the supported region the
#' budget is zero, and a vector adds only its own prediction. The limits
#' therefore contain the conditional limits, and they widen most where a
#' prediction depends on a scale that the data locate poorly.
#'
#' This construction extends profile-wise analysis (Simpson and Maclaren
#' 2023), a workflow that carries the parameter values a profile likelihood
#' supports through to predictions. Their profile-wise prediction sets follow
#' each parameter's profile path, with the other parameters at their best
#' values. `profile_predict()` also keeps the coefficient uncertainty at each
#' sigma vector through the remaining likelihood budget, so it extends their
#' workflow rather than reproducing the construction published in the paper.
#'
#' # Which sigma vectors are searched
#'
#' * **One smooth scale.** `grid_points` (41) log-spaced values over the
#'   sigma values that the profile supports, widened by one profile value on
#'   each side.
#' * **Two smooth scales.** A `grid_points` by `grid_points` (21 by 21)
#'   log-spaced grid over the box that the two profiles support. The region
#'   that two scales support together reaches, along each axis, exactly the
#'   values that axis's profile supports, so the box holds the whole region.
#'   An axis whose end still holds a supported vector is extended one step at
#'   a time.
#' * **Three or more smooth scales.** The supported points of each scale's
#'   profile, where the other scales sit at their best values. This union of
#'   univariate profiles costs little, but it can miss combinations of scales
#'   that the data support together, so the result is labeled approximate
#'   (`attr(x, "approximate")`). In the coverage simulation described below,
#'   with two scales, this union fell 0.5 to 1.0 coverage points short of the
#'   grid, and short of 0.95 by more than its simulation error in 4 of 12
#'   scenarios.
#'
#' After the grid, one refinement pass adds the geometric midpoints next to
#' every grid value within 1 log-likelihood unit of the cutoff, which halves
#' the step across the supported region. The supported points of the
#' profiles are always included, and they also supply the sigma-only
#' columns.
#'
#' The search costs one refit per grid value, then one refit and one
#' prediction per supported vector. Two scales usually give a few hundred to
#' about two thousand supported vectors, and a wide supported region gives
#' the most. Use `n_cores` to run the work on parallel workers, `grid_points`
#' to search more coarsely, or `max_vectors` to predict at fewer vectors.
#'
#' # Predict across a raster
#'
#' Give the source layers as `newdata`, in a projected or local planar
#' coordinate reference system at the prepared resolution, as
#' [kernel_scale.raster()] needs for `match_buffer = TRUE`. At every supported
#' sigma vector, the layers are smoothed at that vector's scales over the
#' preparation footprint, standardized with that vector's training mean and
#' standard deviation, and, with `raster_args = list(clamp = TRUE)`, clamped
#' to that vector's training range. The model refit at that vector then
#' predicts every cell, and the function keeps running lower and upper limits,
#' two numbers per cell, so memory does not grow with the number of vectors.
#'
#' Each vector costs about one call of [kernel_scale.raster()] and one of
#' [predict.multiScaleR()] on the map. The function maps the estimate first,
#' then prints the number of vectors and an estimated time. Use `max_vectors`
#' to map fewer vectors and `n_cores` to map them on parallel workers. Cells
#' at the survey points reproduce the point limits when the points sit at
#' cell centers and the inputs were prepared without distance bins
#' (`bin = FALSE`); binning moves them slightly.
#'
#' # Coverage and when to trust the limits
#'
#' A coverage simulation checked how often each kind of interval held the
#' true expected response at the fitted sites, in 18 scenarios: one or two
#' Gaussian kernel scales, independent or correlated layers, Poisson counts or
#' binary responses, and 75, 150, or 300 points, with 300 data sets each and
#' the refit backend. The conditional limits from `predict()` covered 0.82 to
#' 0.92 against a nominal 0.95. Limits built as here, on a grid, covered 0.940
#' to 0.961 in 17 of the 18 scenarios, and their median width was 1.10 to
#' 1.27 times that of the conditional limits. The exception was the hardest
#' scenario, two correlated scales with counts at 300 points, where coverage
#' was 0.937 even on a fully refined grid. With correlated scales, these
#' limits can therefore fall 1 to 2 points short of nominal, even in
#' well-sampled data. The shortfall came from data sets whose estimated scales
#' lay far from the truth, not from the grid.
#'
#' Keep these limits in mind:
#' * They are pointwise. Each row's interval aims for `level` on its own. In
#'   the simulation, all of the first 50 sites were covered together in only
#'   47% to 79% of data sets, so they are not a band for a whole map at once.
#' * The coefficient part is a Wald approximation at each sigma vector, so the
#'   limits share its weaknesses, for example with few observations or near
#'   separation in a binary model.
#' * They describe the expected response, not a future observation, so they
#'   leave out observation noise.
#' * The simulation used one landscape, the refit backend, fitted sites, and at
#'   most two scales. Gaussian and negative binomial responses, new points,
#'   raster cells, and three or more scales were not simulated.
#'
#' On the analytic backends, `predict(fit, uncertainty = "joint")` also adds
#' scale uncertainty, by the delta method. It is refused under weak
#' identification or competing scale modes, and it holds a scale at a search
#' bound fixed. Those are the cases where scale uncertainty matters most, and
#' these limits remain available in them.
#'
#' # Hard radii
#'
#' Landscape metrics, unweighted surface metrics, and covariates fitted with
#' `kernel = "fixed"` have a hard radius, whose likelihood changes in steps,
#' so a chi-square cutoff does not apply to it. Each radius stays at its
#' estimate, every smooth scale is profiled and searched with the radii held
#' fixed, and `attr(x, "conditional_on")` names them. When every scale is a
#' hard radius, `lower` and `upper` equal the conditional limits.
#'
#' # Scales at a search bound
#'
#' When the supported scales reach `min_D` or `max_D`, the limits on that side
#' are cut off by the search range rather than by the data.
#' `attr(x, "open_at_bound")` flags each covariate and side, and the function
#' warns once. Widen `max_D` (or lower `min_D`) in [kernel_prep()] and refit
#' before you rely on those limits. If the profile or the grid finds a
#' log-likelihood more than 0.001 units above the fit, the fit missed its
#' optimum: the cutoff then uses the higher value, and the function warns.
#' Refit with more starting values before you rely on the estimates or the
#' limits.
#'
#' # How to read the output
#'
#' Compare `upper - lower` with `upper_conditional - lower_conditional` row by
#' row. A ratio near 1 means the scales hardly matter for that prediction. A
#' ratio well above 1 means the prediction depends on a scale that the data
#' locate poorly, and the sigma-only columns show which scale moves it most.
#' `attr(x, "vectors")` lists the supported sigma vectors, and its
#' `multiplier` column shows how many standard errors each one adds: 1.96 at
#' the estimate (for 95%), falling to 0 at the edge of the region. Check
#' `attr(x, "open_at_bound")` before you report a limit.
#'
#' @references
#' Simpson, M. J., & Maclaren, O. J. (2023). Profile-Wise Analysis: a profile
#' likelihood-based workflow for identifiability analysis, estimation, and
#' prediction with mechanistic mathematical models. *PLoS Computational
#' Biology*, 19, e1011515. \doi{10.1371/journal.pcbi.1011515}
#'
#' @seealso [predict.multiScaleR()] for conditional and delta-method limits,
#'   [profile_sigma()] and [profile_sigma_pair()] for the likelihood surfaces
#'   behind the search, [multiScaleR-prediction] and [prediction_contract] for
#'   what a prediction includes, and
#'   `vignette("v09-estimates-and-intervals", package = "multiScaleR")` for
#'   scale intervals.
#'
#' @examples
#' \donttest{
#' data("pts")
#' data("count_data")
#' hab <- terra::rast(system.file("extdata", "hab.tif",
#'                                package = "multiScaleR"))
#' kernel_inputs <- kernel_prep(pts = pts, raster_stack = hab, max_D = 250,
#'                              kernel = "gaussian", verbose = FALSE)
#' mod <- glm(y ~ hab, family = poisson,
#'            data = data.frame(count_data["y"], kernel_inputs$kernel_dat))
#' opt <- multiScale_optim(fitted_mod = mod, kernel_inputs = kernel_inputs,
#'                         verbose = FALSE)
#'
#' ## Expected counts with limits that include the uncertainty in sigma
#' pp <- profile_predict(opt, verbose = FALSE)
#' head(pp[, c("fit", "lower", "upper",
#'             "lower_conditional", "upper_conditional")])
#'
#' ## How much wider than the limits that hold sigma at its estimate
#' summary((pp$upper - pp$lower) /
#'           (pp$upper_conditional - pp$lower_conditional))
#'
#' ## The supported sigma values (m) and the standard errors each adds
#' head(attr(pp, "vectors"))
#'
#' ## Reuse a profile, and predict the linear predictor instead
#' prof <- profile_sigma(opt, method = "profile", refine = TRUE,
#'                       verbose = FALSE)
#' pp_link <- profile_predict(opt, profile = prof, type = "link",
#'                            verbose = FALSE)
#'
#' ## Map the limits. The source layer needs a planar coordinate reference
#' ## system, and max_vectors keeps this example short.
#' terra::crs(hab) <- "local"
#' limits <- profile_predict(opt, hab, profile = prof, max_vectors = 10,
#'                           verbose = FALSE)
#' terra::plot(limits)   # expected count, then the lower and upper limits
#' }
#'
#' @export
profile_predict <- function(object,
                            newdata = NULL,
                            kernel_inputs = NULL,
                            profile = NULL,
                            scales = c("auto", "grid", "univariate"),
                            level = 0.95,
                            type = c("response", "link"),
                            grid_points = NULL,
                            n_cores = NULL,
                            max_vectors = NULL,
                            raster_args = list(),
                            verbose = TRUE,
                            ...) {
  .msr_pp_refuse(object)
  scales <- match.arg(scales)
  type <- match.arg(type)
  validate_scalar_numeric(level, "level", lower = 0, upper = 1,
                          inclusive_lower = FALSE, inclusive_upper = FALSE)
  validate_scalar_logical(verbose, "verbose")
  if (!is.null(n_cores))
    validate_scalar_numeric(n_cores, "n_cores", integerish = TRUE, positive = TRUE)
  if (!is.null(grid_points)) {
    validate_scalar_numeric(grid_points, "grid_points", integerish = TRUE, positive = TRUE)
    if (grid_points < 5) stop("`grid_points` must be at least 5.", call. = FALSE)
  }
  if (!is.null(max_vectors)) {
    validate_scalar_numeric(max_vectors, "max_vectors", integerish = TRUE, positive = TRUE)
    if (max_vectors < 2) stop("`max_vectors` must be at least 2.", call. = FALSE)
  }
  # A raster holds the source layers. Each supported sigma vector smooths and
  # standardizes them again, so kernel_scale.raster() output is refused.
  raster <- inherits(newdata, "SpatRaster")
  controls <- .msr_pp_raster_controls(raster_args, raster)
  if (raster) {
    if (!is.null(kernel_inputs))
      stop("Raster predictions do not take `kernel_inputs`.", call. = FALSE)
    if (!is.null(attr(newdata, "multiScaleR_projection")))
      stop("Supply the source layers that kernel_scale.raster() takes, not its ",
           "output: profile_predict() smooths and standardizes them again at every ",
           "supported sigma vector.", call. = FALSE)
  }

  covs <- rownames(object$scale_est)
  p <- length(covs)
  ki <- object$kernel_inputs
  # Hard radii (kernel = "fixed", landscape metrics, unweighted surface
  # metrics) have stepped likelihoods, so they stay at their estimates. The
  # helper also lists declared fixed-radius metrics, which have no scale here.
  hard <- intersect(covs, .msr_hard_radius_covariates(ki$scale_vars, ki$kernel, covs))
  held <- match(hard, covs)
  free <- setdiff(seq_len(p), held)
  half_chisq <- stats::qchisq(level, 1) / 2

  # The estimate: the link predictions and conditional standard errors of
  # predict(object, uncertainty = "conditional"), at the fitted rows for a
  # raster. A model whose native prediction has no link-scale standard errors
  # stops here, before any profiling.
  rows_data <- if (raster) NULL else newdata
  rows_inputs <- if (raster) NULL else kernel_inputs
  est <- tryCatch(.msr_pp_link(object, rows_data, rows_inputs, ...), error = function(e)
    stop("profile_predict() needs link-scale predictions with standard errors, ",
         "and predict(object, type = \"link\", se.fit = TRUE, uncertainty = ",
         "\"conditional\") failed for these rows: ", conditionMessage(e), call. = FALSE))
  linkinv <- if (type == "response")
    .msr_pp_linkinv(object, rows_data, rows_inputs, est$eta, ...) else identity
  # The map at the estimate, which also times one sigma vector.
  if (raster) {
    started <- proc.time()[["elapsed"]]
    est_map <- tryCatch(.msr_pp_raster_link(object, newdata, controls$smoothing, ...),
      error = function(e) stop("profile_predict() could not map the estimate: ",
                               conditionMessage(e), call. = FALSE))
    map_seconds <- proc.time()[["elapsed"]] - started
  }

  # Which sigma vectors to search: a grid over the supported region for one
  # or two smooth scales, the univariate profiles otherwise.
  set <- if (!length(free)) "estimate" else if (scales != "auto") scales else
    if (length(free) <= 2L) "grid" else "univariate"
  if (set == "grid" && length(free) > 2L)
    stop("scales = \"grid\" supports one or two smooth scales; this fit has ",
         length(free), ". Use scales = \"univariate\" (or \"auto\").", call. = FALSE)
  approximate <- set == "univariate" && length(free) >= 2L
  if (is.null(grid_points)) grid_points <- if (length(free) == 1L) 41L else 21L

  value_hat <- object$optim_results$value
  ll_hat <- -value_hat
  prof <- if (length(free))
    .msr_pp_profile(object, profile, level, held, n_cores, verbose)

  # Every evaluated sigma vector: map-unit scales, the log-likelihood with
  # coefficients (and any shapes or dispersion) at their conditional
  # maximum, the full parameter vector, and whether the vector lies on the
  # univariate profile path of each free scale (for the sigma-only columns).
  solver <- .msr_profile_solver(object, value_hat + half_chisq)
  # One PSOCK cluster, started when first needed, serves the grid search and
  # the predictions.
  cluster <- .msr_pp_cluster(object, n_cores)
  on.exit(cluster$stop(), add = TRUE)
  evaluator <- .msr_pp_evaluator(object, solver, cluster, value_hat + half_chisq)
  store <- .msr_pp_store(covs, length(free))
  store$add(rbind(object$scale_est$Mean), "estimate", ll = ll_hat,
            par = list(solver$par_hat), path = seq_along(free))

  ll_ref <- ll_hat
  if (!is.null(prof)) {
    pl <- prof$profiles$LL
    if (any(is.finite(pl))) ll_ref <- max(ll_ref, pl[is.finite(pl)])
  }
  cut_now <- function() max(ll_ref, store$ll[is.finite(store$ll)]) - half_chisq
  evaluate <- function(S) {
    res <- evaluator$run(lapply(seq_len(nrow(S)), function(i) solver$coord(S[i, ])))
    list(ll = vapply(res, function(r) if (is.null(r)) -Inf else -r$value, numeric(1)),
         par = lapply(res, function(r) r$par))
  }

  # Supported rows of each univariate profile, refit at their full vectors.
  if (length(free)) {
    for (jj in seq_along(free)) {
      rows <- .msr_pp_profile_rows(prof, covs, free[jj], cut_now())
      if (nrow(rows)) store$add(rows, "profile", evaluate = evaluate, path = jj)
    }
  }

  # The grid over the box that the univariate profiles support.
  if (set == "grid") {
    base <- object$scale_est$Mean
    box <- lapply(free, function(j) {
      r <- prof$profiles[prof$profiles$variable == covs[j], , drop = FALSE]
      .msr_pp_box(r$sigma, r$LL, cut_now(), object$min_D, object$max_D)
    })
    eval_free <- function(Z, src) {
      S <- matrix(base, nrow(Z), p, byrow = TRUE, dimnames = list(NULL, covs))
      S[, free] <- Z
      store$add(S, src, evaluate = evaluate,
                path = if (length(free) == 1L) 1L else integer())
    }
    .msr_pp_grid(box, grid_points, object$min_D, object$max_D, eval_free, store,
                 cut_now, verbose)
  }

  # The retained set and its cutoff.
  ll_max <- max(ll_ref, store$ll[is.finite(store$ll)])
  cut <- ll_max - half_chisq
  retained <- which(is.finite(store$ll) & store$ll >= cut)
  if (ll_max > ll_hat + 1e-3)
    warning(sprintf(paste0(
      "profile_predict() found a log-likelihood %s units higher than the fitted model, ",
      "so the fit missed its optimum. The cutoff uses the higher value. Refit with ",
      "more starting values before you rely on the estimates or these limits."),
      format(signif(ll_max - ll_hat, 3))), call. = FALSE)
  # Where the supported set reaches a search bound, the limits on that side
  # are set by the bound, not by the data.
  supported <- store$S[retained, , drop = FALSE]
  open <- data.frame(covariate = covs[free],
    lower = vapply(free, function(j) any(supported[, j] <= object$min_D * (1 + 1e-6)), logical(1)),
    upper = vapply(free, function(j) any(supported[, j] >= object$max_D * (1 - 1e-6)), logical(1)),
    stringsAsFactors = FALSE)
  thinned <- NULL
  if (!is.null(max_vectors) && length(retained) > max_vectors) {
    keep <- .msr_pp_thin(store$S[retained, free, drop = FALSE],
                         first = match("estimate", store$src[retained]), n = max_vectors)
    thinned <- c(retained = length(retained), kept = length(keep))
    retained <- retained[keep]
  }

  # Predict at every retained vector and keep the running union. Each task
  # holds a vector's parameters, its multiplier sqrt(2 * (LL - cut)), and the
  # profile paths it lies on.
  tasks <- lapply(retained, function(k)
    list(par = store$par[[k]], w = sqrt(2 * max(0, store$ll[k] - cut)),
         estimate = identical(store$src[k], "estimate"), path = which(store$path[k, ])))
  workers <- if (!is.null(n_cores) && n_cores > 1L &&
                   sum(!vapply(tasks, `[[`, logical(1), "estimate")) >= 2L * n_cores)
    n_cores else 1L
  if (verbose && length(tasks) > 1L) {
    if (raster) {
      total <- length(tasks) * map_seconds / workers
      cat(sprintf(paste0("Mapping %d supported sigma vectors%s. The estimate took %.1f s, ",
                         "so this takes about %s.\n"), length(tasks),
                  if (workers > 1L) sprintf(" on %d workers", workers) else "",
                  map_seconds, if (total < 120) sprintf("%.0f s", total) else
                    sprintf("%.1f min", total / 60)))
    } else cat(sprintf("Predicting at %d supported sigma vectors...\n", length(tasks)))
  }
  union <- .msr_pp_union(object, tasks, cluster, workers,
    if (raster) list(mode = "raster", raw = newdata, smoothing = controls$smoothing,
                     est = est_map) else
      list(mode = "points", newdata = newdata, kernel_inputs = kernel_inputs, est = est,
           n = length(est$eta), n_paths = length(free)),
    ...)
  if (union$skipped)
    warning(sprintf(paste0("%d of %d supported sigma vectors could not be refit for ",
                           "prediction and were left out of the union."),
                    union$skipped, length(tasks)), call. = FALSE)
  # A cell or row that no vector reached keeps Inf; report it as missing.
  fix <- function(x) { x[!is.finite(x)] <- NA_real_; x }

  if (raster) {
    fit_link <- terra::values(est_map[[1L]], mat = FALSE)
    out <- terra::rast(est_map[[1L]], nlyrs = 3L)
    terra::values(out) <- cbind(linkinv(fit_link), linkinv(fix(union$lower)),
                                linkinv(fix(union$upper)))
    names(out) <- c("fit", "lower", "upper")
    if (!is.null(controls$output$filename))
      out <- do.call(terra::writeRaster, c(list(x = out, filename = controls$output$filename,
        overwrite = isTRUE(controls$output$overwrite)), controls$output$wopt))
  } else {
    z <- stats::qnorm((1 + level) / 2)
    out <- data.frame(fit = linkinv(est$eta), lower = linkinv(fix(union$lower)),
                      upper = linkinv(fix(union$upper)),
                      lower_conditional = linkinv(est$eta - z * est$se),
                      upper_conditional = linkinv(est$eta + z * est$se))
    for (jj in seq_along(free)) {
      out[[paste0("lower_sigma_", covs[free[jj]])]] <- linkinv(fix(union$att_lo[, jj]))
      out[[paste0("upper_sigma_", covs[free[jj]])]] <- linkinv(fix(union$att_hi[, jj]))
    }
    if (!is.null(est$rows) && !anyDuplicated(est$rows)) rownames(out) <- est$rows
  }

  if (any(open$lower | open$upper)) {
    side <- c(if (any(open$upper)) paste0("the upper bound (max_D = ", format(object$max_D),
                                          ") for ", paste0("`", open$covariate[open$upper], "`", collapse = ", ")),
              if (any(open$lower)) paste0("the lower bound (min_D = ", format(object$min_D),
                                          ") for ", paste0("`", open$covariate[open$lower], "`", collapse = ", ")))
    warning(paste0("The supported scales reach ", paste(side, collapse = " and "),
                   ", so the limits are cut off by the search range, not by the data. ",
                   "Widen max_D (or lower min_D) in kernel_prep() and refit before you ",
                   "rely on them."), call. = FALSE)
  }
  zero <- if (!is.null(prof$zero_effect)) prof$zero_effect[covs[free]] else
    stats::setNames(rep(NA_real_, length(free)), covs[free])
  zero_supported <- stats::setNames(is.finite(zero) & zero >= cut, covs[free])

  vectors <- data.frame(store$S[retained, , drop = FALSE], check.names = FALSE)
  shapes <- .msr_pp_shapes(object, store$par[retained])
  if (!is.null(shapes)) vectors <- cbind(vectors, shapes)
  vectors$LL <- store$ll[retained]
  vectors$budget <- store$ll[retained] - cut
  vectors$multiplier <- sqrt(2 * pmax(0, vectors$budget))
  vectors$source <- store$src[retained]
  rownames(vectors) <- NULL

  if (verbose && approximate)
    cat("Note: with", length(free), "smooth scales the interval is a union over the",
        "univariate profiles, an approximation that can be narrower than the",
        "joint region.\n")

  attr(out, "vectors") <- vectors
  attr(out, "open_at_bound") <- open
  attr(out, "conditional_on") <- hard
  attr(out, "zero_effect_supported") <- zero_supported
  attr(out, "level") <- level
  attr(out, "type") <- type
  attr(out, "construction") <- "prediction_profile_union"
  attr(out, "parameter_set") <- set
  attr(out, "approximate") <- approximate
  attr(out, "cutoff") <- cut
  attr(out, "thinned") <- thinned
  attr(out, "prediction_contract") <- .msr_pp_contract(object, type, set, approximate,
                                                      hard, level, raster)
  out
}


# ---- Checks ------------------------------------------------------------------

# Fits that profile_predict() refuses, each with the reason.
.msr_pp_refuse <- function(object) {
  if (inherits(object, "multiScaleR_joint"))
    stop("profile_predict() does not support multiScale_joint() fits, which are ",
         "experimental and have their own likelihood. Use the separate ",
         "multiScale_optim() fits.", call. = FALSE)
  .msr_stop_bayes_fit(object, "profile_predict")
  if (!inherits(object, "multiScaleR"))
    stop("`object` must be a fitted `multiScaleR` object from multiScale_optim().",
         call. = FALSE)
  if (identical(object$backend, "conditional_logit"))
    stop("profile_predict() does not support conditional_logit fits: their scale ",
         "profiles hold the other scales fixed, and their predictions are ",
         "probabilities within choice sets.", call. = FALSE)
  if (identical(object$backend, "joint_mixed"))
    stop("profile_predict() does not support the experimental joint_mixed backend ",
         "yet. Use predict(fit, se.fit = TRUE, uncertainty = \"conditional\") for ",
         "conditional standard errors.", call. = FALSE)
  value <- object$optim_results$value
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value))
    stop("`object` lacks the fitted log-likelihood that profile_predict() needs.",
         call. = FALSE)
  if (!.msr_analytic_backend(object)) {
    model <- .analysis_model(object$opt_mod)
    if (methods::is(model, "unmarkedFit"))
      stop("profile_predict() does not support unmarked models yet: their native ",
           "predictions are component tables rather than link-scale standard errors.",
           call. = FALSE)
    family <- tryCatch(stats::family(model)$family, error = function(e) NULL)
    if (is.character(family) && length(family) == 1L && startsWith(family, "quasi"))
      stop("profile_predict() needs a likelihood, and quasi families have none.",
           call. = FALSE)
  }
  invisible(NULL)
}

# Link predictions and conditional standard errors at one fit, through
# predict.multiScaleR() so every backend keeps its own formula, offset,
# factor, and standardization rules.
.msr_pp_link <- function(object, newdata, kernel_inputs, ...) {
  out <- predict.multiScaleR(object, newdata = newdata, kernel_inputs = kernel_inputs,
                             type = "link", se.fit = TRUE, uncertainty = "conditional", ...)
  fit <- if (is.list(out) && !is.data.frame(out)) out$fit
  se <- if (is.list(out) && !is.data.frame(out)) out$se.fit
  if (!is.numeric(fit) || !is.numeric(se) || NCOL(fit) != 1L || NCOL(se) != 1L ||
      length(fit) != length(se))
    stop("profile_predict() needs one link-scale prediction and standard error per ",
         "row, and this model's native prediction does not return them.", call. = FALSE)
  rows <- if (!is.null(names(fit))) names(fit) else rownames(fit)
  list(eta = as.numeric(fit), se = as.numeric(se), rows = rows)
}

# The inverse link for type = "response". The model's expected response must
# be the inverse link of its linear predictor, which fails for, among others,
# zero-inflated and hurdle models and models without a response scale.
.msr_pp_linkinv <- function(object, newdata, kernel_inputs, eta, ...) {
  if (.msr_analytic_backend(object)) return(object$opt_mod$family$linkinv)
  family <- tryCatch(stats::family(.analysis_model(object$opt_mod)), error = function(e) NULL)
  mu <- tryCatch(predict.multiScaleR(object, newdata = newdata, kernel_inputs = kernel_inputs,
                                     type = "response", ...),
                 error = function(e) NULL)
  ok <- is.function(family$linkinv) && is.numeric(mu) && NCOL(mu) == 1L &&
    length(mu) == length(eta) &&
    isTRUE(all.equal(as.numeric(mu), family$linkinv(eta), tolerance = 1e-6,
                     check.attributes = FALSE))
  if (!ok)
    stop("type = \"response\" needs a model whose expected response is the inverse ",
         "link of its linear predictor, and this model's is not (for example, a ",
         "zero-inflated, hurdle, or Cox model). Use type = \"link\".", call. = FALSE)
  family$linkinv
}


# ---- The univariate profiles -------------------------------------------------

# The profile of every smooth scale: the supplied one, after checks, or a new
# one from profile_sigma(method = "profile", refine = TRUE). With hard radii,
# the smooth scales are profiled here with the radii held at their estimates,
# which profile_sigma() does not offer.
.msr_pp_profile <- function(object, profile, level, held, n_cores, verbose) {
  covs <- rownames(object$scale_est)
  if (!is.null(profile)) {
    if (!inherits(profile, "sigma_profile") || !identical(profile$method, "profile") ||
        is.null(profile$ridge))
      stop("`profile` must come from profile_sigma(method = \"profile\").", call. = FALSE)
    if (!isTRUE(all.equal(profile$level, level)))
      stop(sprintf("`level` (%s) must equal the level of `profile` (%s).",
                   format(level), format(profile$level)), call. = FALSE)
    if (!identical(names(profile$opt_sigma), covs) ||
        !isTRUE(all.equal(unname(profile$opt_sigma), object$scale_est$Mean, tolerance = 1e-8)))
      stop("`profile` was computed from a different fit.", call. = FALSE)
    if (length(held))
      stop("This fit has hard-radius covariates, so leave `profile = NULL`: ",
           "profile_predict() profiles the smooth scales with the radii held fixed.",
           call. = FALSE)
    return(profile)
  }
  if (length(held)) return(.msr_pp_held_profile(object, level, held, verbose))
  # Analytic profiles always run serially. The profile's own warning about a
  # missed optimum is replaced by one warning from profile_predict().
  cores <- if (.msr_analytic_backend(object)) NULL else n_cores
  withCallingHandlers(
    profile_sigma(object, method = "profile", refine = TRUE, level = level,
                  n_cores = cores, verbose = verbose),
    warning = function(w) {
      if (grepl("missed its optimum", conditionMessage(w), fixed = TRUE))
        invokeRestart("muffleWarning")
    })
}

# Profile solver for the refit backend that also holds the scales in `held`
# (hard radii) at their estimates, in profile refits and in the fits of the
# model without a covariate.
.msr_pp_held_solver <- function(object, cutoff, held) {
  solver <- .msr_profile_solver(object, cutoff)
  par_hat <- solver$par_hat
  fit <- solver$fit
  bounds <- parameter_bounds(object)
  solver$fit <- function(j, coord, starts) {
    extra <- setdiff(held, j)
    fit(c(j, extra), c(coord, par_hat[extra]), starts)
  }
  solver$zero <- function(j, starts = NULL)
    .msr_refit_zero_effect(object, j, rbind(par_hat, starts), bounds$lower, bounds$upper,
                           control = list(maxit = 250, factr = 1e9), hold = held)
  solver
}

# Univariate profiles of the smooth scales with the hard radii held fixed, in
# the layout of profile_sigma(method = "profile"): `profiles`, `ridge`, and
# `zero_effect`. Same base grid (10 log-spaced values from min_D to max_D) and
# refinement as profile_sigma(refine = TRUE), run serially.
.msr_pp_held_profile <- function(object, level, held, verbose) {
  covs <- rownames(object$scale_est)
  p <- length(covs)
  value_hat <- object$optim_results$value
  cutoff <- value_hat + stats::qchisq(level, 1) / 2
  solver <- .msr_pp_held_solver(object, cutoff, held)
  range <- c(max(object$min_D, 1e-3), object$max_D)
  sigma_seq <- exp(seq(log(range[1]), log(range[2]), length.out = 10L))
  sigma_seq[c(1L, 10L)] <- range
  free <- setdiff(seq_len(p), held)
  curves <- lapply(free, function(j) {
    if (verbose) cat(sprintf("Profiling '%s' with hard radii held fixed...\n", covs[j]))
    spec <- list(coord = solver$coord, sigma_hat = solver$sigma(solver$par_hat[j]),
                 solver = solver, value_hat = value_hat, par_hat = solver$par_hat,
                 zero = solver$zero(j))
    .msr_profile_curve(j, sigma_seq, spec, cutoff, refine = TRUE, max_added = 20L)
  })
  profiles <- do.call(rbind, lapply(seq_along(free), function(i) {
    cv <- curves[[i]]
    data.frame(variable = covs[free[i]], sigma = cv$sigma, LL = -cv$value,
               status = ifelse(is.na(cv$value), "failed",
                               ifelse(cv$usable, "profile", "unconverged")),
               supported = cv$value < cutoff, stringsAsFactors = FALSE)
  }))
  ridge <- do.call(rbind, lapply(seq_along(free), function(i) {
    cv <- curves[[i]]
    m <- do.call(rbind, lapply(seq_along(cv$par), function(k) {
      if (is.null(cv$par[[k]]) || is.na(cv$value[k])) rep(NA_real_, p) else
        unname(solver$sigmas(cv$par[[k]]))
    }))
    out <- data.frame(covs[free[i]], cv$sigma, m, stringsAsFactors = FALSE)
    names(out) <- c("variable", "sigma", covs)
    out
  }))
  zero <- stats::setNames(vapply(curves, function(cv)
    if (is.null(cv$zero)) NA_real_ else -cv$zero$value, numeric(1)), covs[free])
  list(profiles = profiles, ridge = ridge, zero_effect = zero, level = level)
}

# Full sigma vectors (map units) of the profile rows of covariate `j` whose
# log-likelihood is at or above `cut`. Rows that failed are dropped.
.msr_pp_profile_rows <- function(prof, covs, j, cut) {
  P <- prof$profiles
  R <- prof$ridge
  pick <- which(P$variable == covs[j] & is.finite(P$LL) & P$LL >= cut)
  S <- as.matrix(R[pick, covs, drop = FALSE])
  # The ridge and profile rows come from the same curves, in the same order.
  same <- R$variable[pick] == P$variable[pick] &
    abs(R$sigma[pick] - P$sigma[pick]) <= 1e-9 * P$sigma[pick]
  S <- S[same & stats::complete.cases(S), , drop = FALSE]
  dimnames(S) <- list(NULL, covs)
  S
}

# Box for one axis: from the profile values at or above `cut`, widened by one
# profile value on each side, inside the search bounds. The projection of the
# joint region onto one axis is that scale's profile region, so the box holds
# the whole region up to the profile's resolution.
.msr_pp_box <- function(sigma, ll, cut, lower, upper) {
  o <- order(sigma)
  sigma <- sigma[o]
  ll <- ll[o]
  ok <- which(is.finite(ll) & ll >= cut)
  if (!length(ok)) return(c(lower, upper))
  i1 <- max(1L, min(ok) - 1L)
  i2 <- min(length(sigma), max(ok) + 1L)
  c(max(lower, sigma[i1]), min(upper, sigma[i2]))
}


# ---- Evaluating sigma vectors ------------------------------------------------

# Store of evaluated sigma vectors. `add()` evaluates rows it has not seen
# (with `evaluate`, or with the supplied `ll` and `par`), marks the profile
# paths in `path`, and returns the store indices of all rows.
.msr_pp_store <- function(covs, n_paths) {
  st <- new.env(parent = emptyenv())
  st$S <- matrix(numeric(0), 0L, length(covs), dimnames = list(NULL, covs))
  st$ll <- numeric(0)
  st$par <- list()
  st$src <- character(0)
  st$key <- character(0)
  st$path <- matrix(FALSE, 0L, n_paths)
  st$add <- function(S, src, evaluate = NULL, ll = NULL, par = NULL, path = integer()) {
    keys <- apply(S, 1L, function(s) paste(signif(s, 12), collapse = ","))
    index <- match(keys, st$key)
    new <- which(is.na(index) & !duplicated(keys))
    if (length(new)) {
      if (is.null(ll)) {
        res <- evaluate(S[new, , drop = FALSE])
        ll_new <- res$ll
        par_new <- res$par
      } else {
        ll_new <- ll[new]
        par_new <- par[new]
      }
      first <- length(st$ll) + 1L
      st$S <- rbind(st$S, S[new, , drop = FALSE])
      st$ll <- c(st$ll, ll_new)
      st$par <- c(st$par, par_new)
      st$src <- c(st$src, rep(src, length(new)))
      st$key <- c(st$key, keys[new])
      st$path <- rbind(st$path, matrix(FALSE, length(new), ncol(st$path)))
      index <- match(keys, st$key)
    }
    if (length(path)) st$path[index, path] <- TRUE
    index
  }
  st
}

# A PSOCK cluster of `n_cores` workers, started on the first get() and
# prepared for the model's packages, with the payload it currently holds.
# stop() ends it. `n_cores` NULL or 1 gives no cluster.
.msr_pp_cluster <- function(object, n_cores) {
  state <- new.env(parent = emptyenv())
  list(
    size = if (is.null(n_cores)) 1L else as.integer(n_cores),
    get = function() {
      if (is.null(state$cl)) {
        state$cl <- makeCluster(n_cores)
        cluster_prep(object$opt_mod, state$cl)
      }
      state$cl
    },
    holds = function(kind) identical(state$payload, kind),
    hold = function(kind) state$payload <- kind,
    stop = function() if (!is.null(state$cl)) .msr_stop_cluster(state$cl))
}

# Evaluate sigma vectors with every scale fixed and any shapes or dispersion
# refit from the estimate. `run(coords)` takes a list of coordinate vectors
# (the solver's scale) and returns, for each, list(value, par) or NULL. On the
# refit backend with more than one core, large batches run on the cluster;
# every fit starts from the estimate, so the values do not depend on the
# number of workers.
.msr_pp_evaluator <- function(object, solver, cluster, cutoff) {
  p <- nrow(object$scale_est)
  one <- function(coord) {
    fit <- solver$fit(seq_len(p), coord, rbind(solver$par_hat))
    if (is.null(fit) || !is.finite(fit$value)) NULL else list(value = fit$value, par = fit$par)
  }
  parallel_ok <- cluster$size > 1L && !.msr_analytic_backend(object)
  list(run = function(coords) {
    if (!parallel_ok || length(coords) < 2L * cluster$size) return(lapply(coords, one))
    cl <- cluster$get()
    if (!cluster$holds("profile")) {
      .msr_prepare_workers(cl,
        payload = .msr_profile_worker_payload(object, list(method = "profile", cutoff = cutoff)),
        probe_par = .msr_estimate_par(object), at = "the estimated scales", task = "profile")
      cluster$hold("profile")
    }
    out <- try(parallel::parLapply(cl, coords, .msr_worker_pp_vector), silent = TRUE)
    if (inherits(out, "try-error"))
      stop("Parallel evaluation of sigma vectors failed: ",
           conditionMessage(attr(out, "condition")), call. = FALSE)
    out
  })
}

# Runs on a worker: the fit at one full vector of scale coordinates (see
# .msr_pp_evaluator()), with the solver built from the stored payload.
.msr_worker_pp_vector <- function(coord) {
  state <- .msr_worker_profile()
  solver <- state$solver
  fit <- solver$fit(seq_len(nrow(state$fit$scale_est)), coord, rbind(solver$par_hat))
  if (is.null(fit) || !is.finite(fit$value)) NULL else list(value = fit$value, par = fit$par)
}

# The grid over the free scales. `box` holds c(lower, upper) for each free
# scale. The base grid has `G` log-spaced values per axis. An axis whose end
# holds a supported value, short of the search bound, is extended one step
# at a time. One refinement pass then adds the geometric midpoints next to
# every value within 1 log-likelihood unit of the cutoff, which halves the
# step where the union is decided. `eval_free(Z, src)` evaluates rows of free
# scale values.
.msr_pp_grid <- function(box, G, min_D, max_D, eval_free, store, cut_now, verbose) {
  d <- length(box)
  axes <- lapply(box, function(b) {
    a <- exp(seq(log(b[1]), log(b[2]), length.out = G))
    a[c(1L, G)] <- b
    a
  })
  step <- vapply(box, function(b) (log(b[2]) - log(b[1])) / (G - 1), numeric(1))
  if (verbose)
    cat(if (d == 1L) sprintf("Evaluating %d sigma values...\n", G) else
      sprintf("Evaluating a %d x %d grid of sigma values...\n", G, G))
  grid_ll <- function(axes) {
    Z <- as.matrix(expand.grid(axes))
    # Evaluate first: `[` would read store$ll before the new rows exist.
    index <- eval_free(Z, "grid")
    array(store$ll[index], dim = lengths(axes))
  }
  L <- grid_ll(axes)
  for (iter in seq_len(2L * G)) {
    sup <- !is.na(L) & L >= cut_now()
    grew <- FALSE
    for (k in seq_len(d)) {
      a <- axes[[k]]
      edge <- function(i) any(if (d == 1L) sup[i] else if (k == 1L) sup[i, ] else sup[, i])
      if (step[k] > 0 && edge(1L) && a[1L] > min_D * (1 + 1e-9)) {
        axes[[k]] <- c(max(min_D, exp(log(a[1L]) - step[k])), axes[[k]])
        grew <- TRUE
      }
      if (step[k] > 0 && edge(length(a)) && a[length(a)] < max_D * (1 - 1e-9)) {
        axes[[k]] <- c(axes[[k]], min(max_D, exp(log(a[length(a)]) + step[k])))
        grew <- TRUE
      }
    }
    if (!grew) break
    L <- grid_ll(axes)
  }

  # Refinement: midpoints next to values within 1 unit of the cutoff.
  hot <- !is.na(L) & L >= cut_now() - 1
  fine <- lapply(axes, function(a) {
    n <- length(a)
    out <- numeric(2L * n - 1L)
    out[seq(1L, by = 2L, length.out = n)] <- a
    if (n > 1L) out[seq(2L, by = 2L, length.out = n - 1L)] <- sqrt(a[-1L] * a[-n])
    out
  })
  near <- function(u) unique(c(floor((u - 1) / 2), ceiling((u - 1) / 2)) + 1L)
  if (d == 1L) {
    u <- seq(2L, by = 2L, length.out = length(axes[[1L]]) - 1L)
    keep <- vapply(u, function(i) any(hot[near(i)]), logical(1))
    Z <- matrix(fine[[1L]][u[keep]], ncol = 1L)
  } else {
    idx <- as.matrix(expand.grid(seq_along(fine[[1L]]), seq_along(fine[[2L]])))
    new <- idx[, 1L] %% 2L == 0L | idx[, 2L] %% 2L == 0L
    keep <- new & vapply(seq_len(nrow(idx)), function(r)
      new[r] && any(hot[near(idx[r, 1L]), near(idx[r, 2L])]), logical(1))
    Z <- cbind(fine[[1L]][idx[keep, 1L]], fine[[2L]][idx[keep, 2L]])
  }
  if (nrow(Z)) {
    if (verbose) cat(sprintf("Refining the grid at %d values near the cutoff...\n", nrow(Z)))
    eval_free(Z, "refine")
  }
  invisible(NULL)
}

# Keep `n` of the rows of `X` (log sigma of the free scales) by farthest-point
# sampling, starting from row `first`, on axes scaled to unit range. Thinning
# keeps the spread of the set and drops near duplicates.
.msr_pp_thin <- function(X, first, n) {
  X <- log(X)
  span <- apply(X, 2L, function(x) diff(range(x)))
  span[span <= 0] <- 1
  X <- sweep(X, 2L, span, "/")
  if (is.na(first)) first <- 1L
  keep <- first
  dist <- sqrt(rowSums(sweep(X, 2L, X[first, ])^2))
  while (length(keep) < n) {
    k <- which.max(dist)
    keep <- c(keep, k)
    dist <- pmin(dist, sqrt(rowSums(sweep(X, 2L, X[k, ])^2)))
  }
  sort(keep)
}


# ---- The union over supported vectors ----------------------------------------

# The union of the link-scale limits over `tasks`, at points or raster cells.
# `target` describes where to predict (see profile_predict()). With more than
# one worker, the main R session handles the estimate and the workers split
# the other vectors, each receiving the model and the target once. Minima and
# maxima do not depend on the order of the vectors, so the result equals the
# serial one.
.msr_pp_union <- function(object, tasks, cluster, workers, target, ...) {
  run <- function(tasks, est) {
    if (identical(target$mode, "raster"))
      .msr_pp_raster_union(object, target$raw, target$smoothing, tasks, est, ...) else
        .msr_pp_points_union(object, target$newdata, target$kernel_inputs, tasks, est,
                             target$n, target$n_paths, ...)
  }
  if (workers <= 1L) return(run(tasks, target$est))
  first <- vapply(tasks, `[[`, logical(1), "estimate")
  main <- run(tasks[first], target$est)
  others <- tasks[!first]
  cl <- cluster$get()
  payload <- c(list(object = object, dots = list(...)), target[setdiff(names(target), "est")])
  if (identical(target$mode, "raster")) payload$raw <- terra::wrap(target$raw)
  parallel::clusterCall(cl, .msr_set_worker_payload, payload)
  cluster$hold("union")
  # Every worker refits one vector at the fitted rows first, and its
  # predictions must match the main R session's.
  expected <- .msr_pp_link(.msr_pp_view(object, others[[1L]]$par), NULL, NULL, ...)$eta
  .msr_pp_check_workers(parallel::clusterCall(cl, .msr_worker_pp_probe, others[[1L]]$par),
                        expected)
  chunks <- split(others, rep(seq_len(workers), length.out = length(others)))
  parts <- try(parallel::clusterApply(cl, unname(chunks), .msr_worker_pp_union), silent = TRUE)
  if (inherits(parts, "try-error"))
    stop("Parallel prediction at the supported sigma vectors failed: ",
         conditionMessage(attr(parts, "condition")), call. = FALSE)
  out <- main
  for (part in parts) {
    out$lower <- pmin(out$lower, part$lower)
    out$upper <- pmax(out$upper, part$upper)
    if (!is.null(out$att_lo)) {
      out$att_lo <- pmin(out$att_lo, part$att_lo)
      out$att_hi <- pmax(out$att_hi, part$att_hi)
    }
    out$skipped <- out$skipped + part$skipped
  }
  out
}

# The union at points: running link limits, and the sigma-only range of each
# free scale over the vectors on its profile path.
.msr_pp_points_union <- function(object, newdata, kernel_inputs, tasks, est, n, n_paths,
                                 ...) {
  out <- list(lower = rep(Inf, n), upper = rep(-Inf, n),
              att_lo = matrix(Inf, n, n_paths), att_hi = matrix(-Inf, n, n_paths),
              skipped = 0L)
  for (task in tasks) {
    pk <- if (isTRUE(task$estimate)) est else tryCatch(
      .msr_pp_link(.msr_pp_view(object, task$par), newdata, kernel_inputs, ...),
      error = function(e) NULL)
    if (is.null(pk) || length(pk$eta) != n) {
      out$skipped <- out$skipped + 1L
      next
    }
    out$lower <- pmin(out$lower, pk$eta - task$w * pk$se)
    out$upper <- pmax(out$upper, pk$eta + task$w * pk$se)
    for (jj in task$path) {
      out$att_lo[, jj] <- pmin(out$att_lo[, jj], pk$eta)
      out$att_hi[, jj] <- pmax(out$att_hi[, jj], pk$eta)
    }
  }
  out
}

# The union across a raster. The running limits are numeric vectors with one
# value per cell, so memory stays flat in the number of vectors.
.msr_pp_raster_union <- function(object, raw, smoothing, tasks, est, ...) {
  n <- terra::ncell(raw)
  out <- list(lower = rep(Inf, n), upper = rep(-Inf, n), skipped = 0L)
  for (task in tasks) {
    pk <- if (isTRUE(task$estimate)) est else tryCatch(
      .msr_pp_raster_link(.msr_pp_view(object, task$par), raw, smoothing, ...),
      error = function(e) NULL)
    if (is.null(pk)) {
      out$skipped <- out$skipped + 1L
      next
    }
    v <- terra::values(pk, mat = TRUE)
    out$lower <- pmin(out$lower, v[, 1L] - task$w * v[, 2L])
    out$upper <- pmax(out$upper, v[, 1L] + task$w * v[, 2L])
  }
  out
}

# Link predictions and conditional standard errors across a raster at one fit
# or view: the source layers are smoothed at its scales and standardized,
# and clamped when asked, with its own training mean, standard deviation, and
# range, then predicted. Returns the two-layer SpatRaster of predict().
.msr_pp_raster_link <- function(object, raw, smoothing, ...) {
  layers <- do.call(kernel_scale.raster, c(list(raster_stack = raw, multiScaleR = object,
    scale_center = TRUE, match_buffer = TRUE, verbose = FALSE), smoothing))
  out <- predict.multiScaleR(object, layers, type = "link", se.fit = TRUE,
                             uncertainty = "conditional", ...)
  if (terra::nlyr(out) != 2L)
    stop("profile_predict() needs one link-scale prediction and standard error per ",
         "cell, and this model's raster prediction does not return them.", call. = FALSE)
  out
}

# Split `raster_args` into kernel_scale.raster() controls, used at every
# sigma vector, and writeRaster() controls for the finished map.
.msr_pp_raster_controls <- function(raster_args, raster) {
  smoothing <- c("clamp", "pct_mx", "fft", "site_values", "offset_values", "include_fixed")
  output <- c("filename", "overwrite", "wopt")
  if (!is.list(raster_args) || (length(raster_args) &&
      (is.null(names(raster_args)) || any(!nzchar(names(raster_args))) ||
       anyDuplicated(names(raster_args)) || any(!names(raster_args) %in% c(smoothing, output)))))
    stop("`raster_args` must be a list that names controls from: ",
         paste(c(smoothing, output), collapse = ", "), ".", call. = FALSE)
  if (length(raster_args) && !raster)
    stop("`raster_args` applies only when `newdata` is a SpatRaster.", call. = FALSE)
  list(smoothing = raster_args[intersect(names(raster_args), smoothing)],
       output = raster_args[intersect(names(raster_args), output)])
}

# Runs on a worker: the union over its share of the vectors, from the
# payload that .msr_pp_union() stored.
.msr_worker_pp_union <- function(tasks) {
  p <- .msr_get_worker_payload()
  if (identical(p$mode, "raster")) {
    raw <- get0("pp_raw", envir = .msr_worker_state, inherits = FALSE)
    if (is.null(raw)) {
      raw <- terra::unwrap(p$raw)
      assign("pp_raw", raw, envir = .msr_worker_state)
    }
    do.call(.msr_pp_raster_union, c(list(p$object, raw, p$smoothing, tasks, NULL), p$dots))
  } else {
    do.call(.msr_pp_points_union, c(list(p$object, p$newdata, p$kernel_inputs, tasks, NULL,
                                         p$n, p$n_paths), p$dots))
  }
}

# Runs on a worker: link predictions at the fitted rows for one vector, or
# the error.
.msr_worker_pp_probe <- function(par) {
  tryCatch({
    p <- .msr_get_worker_payload()
    list(value = do.call(.msr_pp_link, c(list(.msr_pp_view(p$object, par), NULL, NULL),
                                         p$dots))$eta, error = NA_character_)
  }, error = function(e) list(value = NULL, error = conditionMessage(e)))
}

# Stop unless every worker reproduced the main session's probe predictions.
.msr_pp_check_workers <- function(results, expected, tolerance = 1e-8) {
  remedy <- " Use `n_cores = NULL` to predict in the main R session instead."
  for (i in seq_along(results)) {
    r <- results[[i]]
    error <- if (is.list(r) && is.character(r$error)) r$error else
      "The worker returned no probe result."
    if (!is.na(error))
      stop("The parallel workers could not refit the model at a supported sigma vector, ",
           "although the main R session could. PSOCK workers start without the objects ",
           "in your R session, so a model that names one of them fails there. Worker ",
           i, " reported: ", error, remedy, call. = FALSE)
    if (!isTRUE(all.equal(as.numeric(r$value), as.numeric(expected), tolerance = tolerance)))
      stop("The parallel workers do not reproduce the main R session's predictions ",
           "(worker ", i, "). A name in the model may refer to a different object on ",
           "the workers, or the workers may have loaded different package versions.",
           remedy, call. = FALSE)
  }
  invisible(TRUE)
}


# ---- Predicting at one sigma vector ------------------------------------------

# A copy of the fit at another parameter vector, for predict(). On the refit
# backend the native model is refit; on the analytic backends the
# coefficients and their conditional covariance are recomputed. The training
# standardization (and the range used for clamping) is that of the vector.
.msr_pp_view <- function(object, par) {
  if (.msr_analytic_backend(object)) .msr_pp_analytic_view(object, par) else
    .msr_pp_refit_view(object, par)
}

.msr_pp_refit_view <- function(object, par) {
  ki <- object$kernel_inputs
  m <- kernel_scale_fn(par = par, d_list = ki$d_list, cov_df = ki$raw_cov,
                       kernel = ki$kernel, fitted_mod = object$fitted_mod_original,
                       join_by = object$join_by, mod_return = TRUE,
                       opt_context = object$opt_context)
  p <- nrow(object$scale_est)
  view <- object
  view$optim_results$par <- par
  # Reported scales must equal the stored parameters times unit_conv exactly.
  view$scale_est$Mean <- par[seq_len(p)] * ki$unit_conv
  if (!is.null(view$shape_est)) {
    active <- !is.na(view$shape_est$Mean)
    view$shape_est$Mean[active] <- par[p + seq_len(p)][active]
  }
  view$opt_mod <- .msr_native_fixed_metadata(m$mod)
  view$scl_params <- .msr_merge_scl_params(primary = m$scl_params, fallback = ki$scl_params)
  view
}

.msr_pp_analytic_view <- function(object, par) {
  pf <- object$profile_fit
  obj <- pf$contract$objective
  nk <- length(obj$engine$parameter_names)
  p <- obj$engine$p
  kp <- unname(par[seq_len(nk)])
  fitted <- obj$evaluate(par)
  vcov <- .msr_pp_conditional_vcov(obj, par)
  if (is.null(vcov)) stop("Conditional coefficient covariance is unavailable.", call. = FALSE)
  u <- object$uncertainty
  u$par[seq_len(nk)] <- kp
  u$par[u$beta_index] <- unname(fitted$beta)
  u$conditional_vcov <- vcov
  kd <- .msr_eval_kernel_engine(obj$engine, kp)
  covs <- rownames(object$scale_est)
  view <- object
  view$uncertainty <- u
  view$profile_fit$par <- unname(par)
  view$scale_est$Mean <- exp(kp[seq_len(p)]) * object$kernel_inputs$unit_conv
  if (!is.null(view$shape_est)) view$shape_est$Mean <- exp(kp[p + seq_len(p)])
  view$optim_results$par <- exp(kp)
  view$optim_results$value <- fitted$value
  view$scl_params <- list(mean = stats::setNames(kd$center, covs),
                          sd = stats::setNames(kd$spread, covs))
  view$opt_mod <- .msr_profile_conditional_model(pf$contract, fitted,
                                                 object$fitted_mod_original, kp)
  view
}

# Coefficient covariance with the kernel parameters held at `par`: the
# coefficient block of the inverse observed information of the coefficients
# and any dispersion, as in the fit's `conditional_vcov`. Poisson and
# binomial models have no dispersion, and a Gaussian residual SD has a zero
# cross derivative with the coefficients at their conditional fit, so their
# block is the exact X'WX inverse. NB2 keeps the numerical Hessian that
# .msr_profile_information() uses. NULL when the information is not usable.
.msr_pp_conditional_vcov <- function(obj, par) {
  fitted <- obj$evaluate(par)
  X <- fitted$design
  if (isTRUE(obj$boundary_nb2) && utils::tail(par, 1L) == 0)
    return(.msr_information_inverse(crossprod(X, X * fitted$curvature))$vcov)
  if (obj$family %in% c("poisson", "binomial", "gaussian")) {
    mu <- fitted$fit$fitted.values
    w <- switch(obj$family,
                poisson = obj$weights * mu,
                binomial = obj$weights * obj$trials * mu * (1 - mu),
                gaussian = obj$weights / fitted$residual_sd^2)
    return(.msr_information_inverse(crossprod(X, X * w))$vcov)
  }
  joint <- .msr_profile_joint(obj, par)
  nk <- length(obj$engine$parameter_names)
  H <- stats::optimHess(joint$par, joint$fn, joint$gr)
  dimnames(H) <- list(names(joint$par), names(joint$par))
  nuisance <- .msr_information_inverse(H[-seq_len(nk), -seq_len(nk), drop = FALSE])$vcov
  if (is.null(nuisance)) return(NULL)
  nb <- length(joint$beta_index)
  nuisance[seq_len(nb), seq_len(nb), drop = FALSE]
}

# Shapes of the retained vectors (expow only), one column per covariate.
.msr_pp_shapes <- function(object, pars) {
  if (!identical(object$kernel_inputs$kernel, "expow")) return(NULL)
  covs <- rownames(object$scale_est)
  p <- length(covs)
  analytic <- .msr_analytic_backend(object)
  hard <- intersect(covs, .msr_hard_radius_covariates(object$kernel_inputs$scale_vars,
                                                      "expow", covs))
  m <- do.call(rbind, lapply(pars, function(par) {
    s <- par[p + seq_len(p)]
    if (analytic) s <- exp(s)
    s[covs %in% hard] <- NA_real_
    s
  }))
  colnames(m) <- paste0("shape_", covs)
  as.data.frame(m)
}

# The prediction contract of a profile_predict() result.
.msr_pp_contract <- function(object, type, set, approximate, hard, level, raster = FALSE) {
  out <- .msr_prediction_contract("likelihood", "prediction_profile_union",
    if (type == "link") "linear_predictor" else "expected_response", type,
    population = "conditional_wald_at_each_supported_scale_vector",
    kernel = "profile_wise_union",
    conditioning = c(if (raster) "raster_cells_smoothed_at_each_scale_vector" else
                       "fixed_prediction_rows",
                     "training_normalization_at_each_scale_vector",
                     if (length(hard)) "hard_radii_at_estimates"),
    integration = list(scales = switch(set, grid = "grid_over_joint_region",
                                       univariate = "union_over_univariate_profiles",
                                       estimate = "estimate_only"),
                       cutoff_df = 1L, level = level),
    intervals = "pointwise_mean_confidence",
    omitted = c("observation_noise",
                if (length(hard)) "hard_radius_uncertainty",
                if (approximate) "joint_scale_region_beyond_univariate_profiles"),
    fixed_inputs = TRUE)
  out$uncertainty$approximate <- approximate
  out$uncertainty$conditional_on <- hard
  out
}
