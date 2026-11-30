#' Profile Model Fit Across Sigma
#'
#' Evaluates the log-likelihood and AICc of a fitted model at a grid of sigma
#' values (or hard radii) for each optimized covariate. The resulting curve
#' shows whether an estimate sits at a clear optimum or on a flat plateau,
#' which tells you how well the data identify the scale of effect. By default
#' the other scales stay at their estimates (a slice). `method = "profile"`
#' refits them at each value, which gives the profile likelihood. Plot the
#' result with [plot.sigma_profile()], and see [profile_sigma_pair()] to
#' profile two scales together.
#'
#' @param x A fitted `multiScaleR` object returned by [multiScale_optim()].
#'   A Bayesian fit from [multiScale_bayes()] is refused; summarize its scales
#'   with [posterior_scales()] instead.
#' @param n_pts Positive integer, at least 3. Number of sigma values in the
#'   generated grid for each covariate. More values give a smoother curve at
#'   the cost of more model refits. Ignored when `sigma_values` is supplied.
#'   Default: `10`.
#' @param metric Character. Which quantity [plot.sigma_profile()] draws:
#'   `"AICc"` (default) or `"LL"` (log-likelihood). Both are always computed.
#'   The log-likelihood is highest, and AICc lowest, at the best-supported
#'   sigma.
#' @param verbose Logical. Print a progress message for each covariate.
#'   Default: `TRUE`.
#' @param n_cores Optional positive integer. Number of CPU cores to use on a
#'   PSOCK cluster. Default: `NULL` (serial). A slice from the default
#'   backend runs one covariate per worker, so it starts at most one worker
#'   per covariate. A profile (`method = "profile"`) runs each covariate as
#'   two warm chains, one on each side of the estimate, so up to twice as
#'   many workers as covariates help, even with one covariate. Each worker
#'   receives the fit's data once and refits the model at the estimated
#'   scales before profiling, and `profile_sigma()` stops if a worker fails
#'   or disagrees with the main R session. PSOCK workers start without the
#'   objects in your R session, so the model's fitting call must not name
#'   them (see "Speed up the search" in [multiScale_optim()]). Starting the
#'   workers takes several seconds, so parallel runs pay off only for slow
#'   refits, such as a profile of an `unmarked` model. The analytic,
#'   conditional-logistic, and joint mixed backends always profile serially.
#' @param spacing Character. Spacing of the generated grid. `"log"` (default)
#'   places more values at small sigma, where the likelihood usually changes
#'   fastest. `"linear"` spaces them evenly. Ignored when `sigma_values` is
#'   supplied.
#' @param sigma_values Optional positive numeric vector of sigma values, in
#'   map units, to evaluate directly. Duplicates are removed and the values
#'   are sorted, and at least 3 unique values are required. When supplied,
#'   `spacing`, `sigma_range`, and `n_pts` are ignored.
#' @param sigma_range Optional positive numeric vector of length 2 giving the
#'   smallest and largest sigma, in map units, of the generated grid. Default:
#'   the search range of the fit, `min_D` to `max_D`. Ignored when
#'   `sigma_values` is supplied.
#' @param method Character. `"slice"` (default) holds every other sigma (and
#'   any shape) at its estimate. It costs one refit per value and shows how
#'   well a scale is identified if the other scales were known. `"profile"`
#'   refits the other scales and shapes at each value as well, which gives
#'   the profile likelihood that `summary(fit, profile = TRUE)` uses. It shows
#'   weak identification, scales that trade roles, and second supported ranges
#'   that a slice hides when layers are correlated. See "Slice or profile"
#'   below. With one covariate and a Gaussian or negative exponential kernel,
#'   the two agree. `"profile"` is not available for `"conditional_logit"`
#'   fits, or for a model with several covariates when any of them has a hard
#'   radius.
#' @param refine Logical. Add sigma values where the curve needs them: where
#'   it crosses the cutoff set by `level`, next to its highest value, and
#'   where it bends or changes sharply. Adds at most 20 values per covariate.
#'   See "Refine the grid" below. Default: `FALSE`.
#' @param level Number between 0 and 1. Confidence level that sets the
#'   cutoff, the log-likelihood `qchisq(level, 1) / 2` below the fitted
#'   maximum (1.92 units for the default `0.95`). Used by `method = "profile"`
#'   and `refine = TRUE`. Default: `0.95`.
#'
#' @return A list of class `sigma_profile` with these elements:
#' * `profiles`: data frame with one row per covariate and evaluated sigma,
#'   and columns `variable` (covariate name), `sigma` (map units), `LL`
#'   (log-likelihood of the refit model), and `AICc`. `LL` and `AICc` are `NA`
#'   where the refit failed. AICc is also `NA` when the number of observations
#'   `n` is not larger than `K + 1`, where `K` is the parameter count. With
#'   `method = "profile"` or `refine = TRUE`, the estimate is one of the rows,
#'   and so are any added values. On the analytic backends (`"profile_glm"`
#'   and `"joint_nb2"`), `slope` gives the slope of `LL` with respect to
#'   log(sigma), computed exactly from the likelihood's gradient. Because the
#'   other parameters sit at their best values, it is also the slope of the
#'   curve itself, and [plot.sigma_profile()] uses it to draw the curve
#'   between values. `method = "profile"` adds three columns:
#'   - `status`: `"profile"`; `"unconverged"`, a refit that stopped early
#'     outside the cutoff, so its `LL` is only a lower bound; or `"failed"`,
#'     every refit failed and `LL` is `NA`.
#'   - `verified`: `TRUE` when independent starts confirmed the value. Every
#'     value outside the cutoff is confirmed.
#'   - `supported`: `TRUE` when `LL` lies above the cutoff, so the profile
#'     likelihood supports that sigma.
#' * `opt_sigma`: named numeric vector with the estimated sigma of each
#'   covariate, in map units.
#' * `metric`: the metric chosen for plotting.
#' * `spacing`: the grid type, `"log"`, `"linear"`, or `"custom"` (for
#'   `sigma_values`).
#' * `sigma_grid`: the base grid of sigma values, shared by all covariates.
#' * `method`, `refine`, `level`: the settings used.
#'
#' With `method = "profile"`, four more elements describe the profile. They
#' are `NULL` for a slice.
#' * `cutoff`: the log-likelihood at the cutoff, the fitted maximum minus
#'   `qchisq(level, 1) / 2`.
#' * `ridge`: data frame with columns `variable` and `sigma`, then one column
#'   per covariate, named for it, holding that covariate's sigma (map units)
#'   in the refit at each profile value. It shows how the other scales move as
#'   one scale changes.
#' * `zero_effect`: named numeric vector with the log-likelihood of the model
#'   without each covariate, with the other scales refit, or `NA` where that
#'   model could not be built (see "Zero-effect check" below).
#' * `better_optimum`: named logical vector, `TRUE` for a covariate whose
#'   profile found a higher log-likelihood than the fit.
#'
#' @details
#' # How the profile is computed
#'
#' For each covariate in turn, sigma is set to each grid value, the model is
#' refit so its coefficients adjust, and the log-likelihood is recorded. With
#' the default `method = "slice"`, every other sigma (and any shape) stays at
#' its estimate, so a model with several covariates gives a slice through the
#' likelihood surface. With `method = "profile"`, the other scales and shapes
#' are refit too, which gives the profile likelihood. AICc counts all free
#' likelihood parameters (including ancillary, `unmarked` detection, and
#' variance parameters) plus the estimated sigma and shape parameters, as in
#' [aic_tab()], and uses the model's observation count. Every value of a
#' profile uses that same count, so AICc differences along a profile are
#' twice the log-likelihood differences.
#'
#' **How to read the profile.** A sharp peak in log-likelihood (or trough in
#' AICc) at the estimate means the data identify the scale well. A flat curve
#' over a wide range means many scales fit about equally well, so treat the
#' estimate with caution. A curve still improving at `max_D` suggests the
#' scale may lie beyond the search range. In that case, increase `max_D` in
#' [kernel_prep()] and refit. For `method = "profile"`, the plot adds a dotted
#' line at the cutoff, and the values above it (`supported`) are the sigma
#' values the profile likelihood supports. Where that range reaches a search
#' limit, the limit is not a confidence limit. Two separate stretches above
#' the line mean that the data support two different scales.
#' `summary(fit, profile = TRUE)` reports the limits of the stretch that
#' contains the estimate. See
#' `vignette("v09-estimates-and-intervals", package = "multiScaleR")`.
#'
#' # Slice or profile
#'
#' A slice answers a narrower question than a profile: how well would the
#' data locate this scale if the other scales were known? When the layers are
#' nearly independent, the two curves agree. When two layers are correlated,
#' a change in one scale can be offset by a change in the other, so the
#' profile is flatter than the slice, and the profile can show a second
#' supported range where the layers trade roles. A slice then understates the
#' uncertainty. In a simulation with two layers whose kernel means were
#' correlated at about 0.92, the slice's 95% range was 24% to 39% narrower
#' than the profile's at the median, and it held the true scale in 38 of 50
#' profiles, against 46 of 50 for the profile.
#'
#' Each profile value fixes sigma and refits every other scale, starting from
#' the solution at the neighboring value and walking outward from the
#' estimate. Any refit gives a log-likelihood that the profile can only
#' exceed, so a warm-started value above the cutoff is enough to show that a
#' sigma is supported. A value below the cutoff is rechecked from independent
#' starts (the estimate and three spread values on the default backend, the
#' stored starts on the analytic backends), and an improvement found there is
#' passed on to the neighboring values. A `"joint_mixed"` profile refits from
#' every eligible start of the fit at each value.
#'
#' A slice costs one refit per value. A profile costs an optimization of the
#' other scales at each value: in tests with two or three covariates, about
#' 20 to 180 refits per value on the default backend, and 25 to 90
#' evaluations of the analytic objective. On the default backend, profile
#' refits stop at a relative tolerance of about 2e-7 (`factr = 1e9` in
#' [stats::optim()]), which moves values by less than 1e-6 log-likelihood
#' units, and an exactly repeated refit reuses its stored likelihood. For slow
#' models such as `unmarked` fits, use a coarse grid, `sigma_values`, or
#' `n_cores`, which runs the two sides of each profile as separate warm
#' chains.
#'
#' **Zero-effect check.** Before it profiles a covariate, `method = "profile"`
#' refits the model with that covariate's terms set to zero, with the other
#' scales refit. That model fits equally well at every sigma of the
#' covariate, so the profile can never fall below its log-likelihood, which
#' `zero_effect` reports. When it lies above the cutoff, every sigma in the
#' range is supported, and the data do not locate that scale.
#' `summary(fit, profile = TRUE)` uses the same check. It requires every term
#' that uses the covariate to vanish when the covariate is zero, as linear
#' terms, products, interactions, and `I(x^2)` do. It is skipped for offsets,
#' random-effect terms, transforms such as `exp()` or `poly()`, a custom
#' `refit_fn`, transformed-expression designs on the analytic backends, and
#' `"joint_mixed"` fits.
#'
#' **A higher optimum.** When a profile value, or the model without a
#' covariate, beats the fitted log-likelihood by more than 0.001 units, the
#' fit missed its optimum. `profile_sigma()` warns, and `better_optimum`
#' flags the covariate. Refit with more or different starting values before
#' you rely on the estimates or intervals.
#'
#' # Refine the grid
#'
#' With `refine = TRUE`, values are added where the curve needs them: in each
#' interval where it crosses the cutoff, so a limit can be read from the plot;
#' next to its highest value; in intervals that touch the supported range and
#' change by more than 1 log-likelihood unit; and next to a value more than 1
#' unit off the straight line through its neighbors (a sharp bend, a dip, or a
#' second peak). Each added value splits an interval at its midpoint on the
#' log scale. Refinement stops when the remaining intervals span less than
#' about 10% of sigma, or after 20 added values per covariate. It cannot find
#' a narrow feature that lies entirely between two grid values, so keep
#' `n_pts` large enough for the base grid to sample the whole range.
#'
#' A value whose refit fails is `NA`. If every refit for a covariate fails,
#' profiling stops with an error instead of returning an artificially flat
#' profile. Keep the model formula and data available to the stored model
#' call, or give [multiScale_optim()] a working `refit_fn`.
#'
#' # Profile a hard radius
#'
#' Landscape metrics, unweighted surface metrics, and every covariate fitted
#' with `kernel = "fixed"` have a hard radius, so a cell either counts fully
#' or not at all. The covariate changes only when the radius passes a cell
#' center, so the likelihood changes in steps. The Hessian standard error is
#' therefore not a useful measure of uncertainty, and the default summary
#' shows `NA` for the standard error and Wald interval. Use this profile to
#' inspect the likelihood, and report the estimate as a radius in map units.
#' The plot joins grid values with straight lines, so it does not show the
#' steps between them, and an interval read from a profile cutoff does not by
#' itself establish coverage for a stepped likelihood. Candidate scales that
#' make a covariate undefined at a modeled observation are rejected during
#' fitting, so all likelihoods compare the same observations. Hard-radius
#' covariates can be profiled in exponential-power fits, and their unused
#' shape positions do not affect the profile or the parameter count. See
#' [multiScaleR-kernels].
#'
#' # Analytic, conditional-logistic, and joint mixed fits
#'
#' Fits from `backend = "profile_glm"`, `"joint_nb2"`, `"conditional_logit"`,
#' and `"joint_mixed"` profile serially, and every sigma value must lie
#' within the fitted bounds (`min_D` to `max_D`). For a `"conditional_logit"`
#' fit, each grid value is the log-likelihood of a native
#' `survival::coxph()` refit at that sigma, with the coefficients refit and
#' every other scale held at its estimate. That backend withholds scale
#' uncertainty, so `summary(fit, profile = TRUE)` returns no profile interval
#' for it. The grid describes the likelihood surface only.
#'
#' For a `"joint_mixed"` fit, each grid value is the log-likelihood of a new
#' native `glmmTMB` fit at that sigma, the same refit the backend uses to
#' check each start. The coefficients, the random-intercept standard
#' deviation, and any NB2 dispersion are re-estimated, the random intercept is
#' integrated out with the Laplace approximation, and every other scale stays
#' at its estimate. A refit that fails gives `NA` at that value, and
#' profiling stops if every refit for a covariate fails.
#'
#' @seealso [plot.sigma_profile()], [profile_sigma_pair()], [multiScale_optim()],
#'   [summary.multiScaleR()], [multiScaleR-kernels].
#'
#' @examples
#' \donttest{
#' data("pts")
#' data("count_data")
#' hab <- terra::rast(system.file("extdata", "hab.tif",
#'                                package = "multiScaleR"))
#'
#' kernel_inputs <- kernel_prep(pts = pts,
#'                              raster_stack = hab,
#'                              max_D = 250,
#'                              kernel = "gaussian",
#'                              verbose = FALSE)
#' mod <- glm(y ~ hab, family = poisson,
#'            data = data.frame(count_data["y"], kernel_inputs$kernel_dat))
#' opt <- multiScale_optim(fitted_mod = mod,
#'                         kernel_inputs = kernel_inputs,
#'                         verbose = FALSE)
#'
#' ## Default: 10 log-spaced values from min_D to max_D
#' prof <- profile_sigma(opt, verbose = FALSE)
#' # Log-likelihood and AICc at each sigma (m)
#' prof$profiles
#' plot(prof)   # AICc is lowest near the estimated sigma (dashed line)
#'
#' ## Linearly spaced values between explicit limits
#' prof <- profile_sigma(opt, n_pts = 8, spacing = "linear",
#'                       sigma_range = c(25, 250), verbose = FALSE)
#'
#' ## Your own sigma values, drawn as log-likelihood
#' prof <- profile_sigma(opt, sigma_values = c(25, 50, 75, 100, 150, 250),
#'                       metric = "LL", verbose = FALSE)
#' plot(prof)   # log-likelihood peaks near the estimate
#'
#' ## A true profile with an adaptive grid. This model has one scale, so the
#' ## profile matches the slice; with correlated layers it is flatter.
#' prof <- profile_sigma(opt, method = "profile", refine = TRUE,
#'                       metric = "LL", verbose = FALSE)
#' prof$profiles   # status, verified, and supported for each sigma (m)
#' plot(prof)      # dotted line: the 95% cutoff
#' }
#'
#' @export
#' @importFrom insight get_parameters n_obs
#' @importFrom stats logLik
profile_sigma <- function(x,
                          n_pts = 10,
                          metric = c("AICc", "LL"),
                          verbose = TRUE,
                          n_cores = NULL,
                          spacing = c("log", "linear"),
                          sigma_values = NULL,
                          sigma_range = NULL,
                          method = c("slice", "profile"),
                          refine = FALSE,
                          level = 0.95) {

  # A Bayesian fit gets a pointer to the Bayesian tools, not a class error.
  .msr_stop_bayes_fit(x, "profile_sigma")
  if (!inherits(x, "multiScaleR")) {
    stop("`x` must be a fitted `multiScaleR` object.", call. = FALSE)
  }
  validate_scalar_logical(verbose, "verbose")
  if (!is.null(n_cores)) {
    validate_scalar_numeric(n_cores, "n_cores", integerish = TRUE, positive = TRUE)
  }
  metric <- match.arg(metric)
  spacing <- match.arg(spacing)
  method <- match.arg(method)
  validate_scalar_logical(refine, "refine")
  validate_scalar_numeric(level, "level", lower = 0, upper = 1,
                          inclusive_lower = FALSE, inclusive_upper = FALSE)

  # Extract components from the multiScaleR object
  unit_conv <- x$kernel_inputs$unit_conv
  scale_est <- x$scale_est
  covs      <- rownames(scale_est)
  n_covs    <- length(covs)

  if (n_covs < 1) {
    stop("`x` does not contain any optimized sigma values to profile.", call. = FALSE)
  }

  # Sigma search range (on original scale)
  min_D <- x$min_D
  max_D <- x$max_D

  # Compute K (number of model parameters) for AICc
  mod <- x$opt_mod
  n <- .msr_model_nobs(mod)
  k_total <- .msr_selection_parameter_count(x)

  if (!is.null(sigma_values)) {
    validate_numeric_vector(sigma_values, "sigma_values", positive = TRUE)
    sigma_seq <- sort(unique(sigma_values))

    if (length(sigma_seq) < 3) {
      stop("`sigma_values` must contain at least 3 unique values.", call. = FALSE)
    }

    grid_type <- "custom"
  } else {
    validate_scalar_numeric(n_pts, "n_pts", integerish = TRUE, positive = TRUE)

    if (n_pts < 3) {
      stop("`n_pts` must be >= 3 for a meaningful profile.", call. = FALSE)
    }

    if (is.null(sigma_range)) {
      sigma_range <- c(min_D, max_D)
      sigma_range[1] <- max(sigma_range[1], 1e-3)
    } else {
      validate_numeric_vector(sigma_range, "sigma_range", length_ = 2,
                              positive = TRUE)
      sigma_range <- sort(sigma_range)
    }

    if (sigma_range[1] >= sigma_range[2]) {
      stop("`sigma_range` must contain two distinct values.", call. = FALSE)
    }

    sigma_seq <- if (spacing == "log") {
      exp(seq(log(sigma_range[1]), log(sigma_range[2]), length.out = n_pts))
    } else {
      seq(sigma_range[1], sigma_range[2], length.out = n_pts)
    }
    # exp(log(x)) can round just outside x (exp(log(20)) < 20). Pin the
    # endpoints so the default grid stays inside the fitted bounds.
    sigma_seq[c(1L, n_pts)] <- sigma_range

    grid_type <- spacing
  }

  # A true profile, or a refined grid, goes through the shared curve engine
  # for every backend (see .msr_profile_sigma_curves()).
  if (identical(method, "profile") || isTRUE(refine)) {
    return(.msr_profile_sigma_curves(x, sigma_seq, grid_type, method, refine, level,
                                     metric, verbose, n_cores, n, k_total))
  }

  clogit <- identical(x$backend, "conditional_logit")
  mixed <- identical(x$backend, "joint_mixed")
  if (.msr_analytic_backend(x) || clogit || mixed) {
    if (!is.null(n_cores) && n_cores > 1L)
      stop(x$backend, " likelihood profiling is serial.", call. = FALSE)
    if (any(sigma_seq < min_D | sigma_seq > max_D))
      stop(sprintf(paste0(
        "%s profiles need sigma values within the fitted bounds, %s to %s ",
        "map units. Supply `sigma_values` or `sigma_range` inside them, or ",
        "omit both to profile the whole fitted range."),
        x$backend, format(min_D), format(max_D)), call. = FALSE)
    # A conditional_logit fit has no refit context. Each grid value is a
    # native clogit refit, with the other scales held at their estimates.
    # A joint_mixed grid value is a cold native glmmTMB refit, again with the
    # other scales at their estimates. A value whose refit fails is NA, so one
    # failure does not stop the call (see .msr_backend_slice_fn()).
    slice_nll <- .msr_backend_slice_fn(x)
    profiles <- do.call(rbind, lapply(seq_len(n_covs), function(j) {
      if (verbose && (clogit || mixed)) cat("Profiling sigma for", covs[j], "\n")
      vals <- lapply(log(sigma_seq / unit_conv), function(z) slice_nll(j, z))
      ll <- -vapply(vals, function(v) as.numeric(v)[1L], numeric(1))
      if (!any(is.finite(ll)))
        stop(sprintf("Could not profile `%s`: every %s failed.", covs[j],
                     if (mixed || clogit) "native refit" else "profile evaluation"),
             call. = FALSE)
      out <- data.frame(variable = covs[j], sigma = sigma_seq, LL = ll,
        AICc = if (n > k_total + 1) -2 * ll + 2 * k_total +
          2 * k_total * (k_total + 1) / (n - k_total - 1) else NA_real_)
      # Exact slopes of the log-likelihood with respect to log sigma.
      if (!(mixed || clogit)) out$slope <- vapply(vals, function(v)
        if (is.null(attr(v, "slope"))) NA_real_ else attr(v, "slope"), numeric(1))
      out
    }))
    return(.msr_sigma_profile_result(profiles, x, metric, grid_type, sigma_seq,
                                     method, refine, level))
  }

  # Profile each covariate. Only the profiled covariate's sigma changes across
  # the grid (see .msr_slice_profile_rows()).
  results <- vector("list", n_covs)
  use_parallel <- !is.null(n_cores) && n_cores > 1 && n_covs > 1

  if (use_parallel) {
    # One covariate per task, so more workers than covariates would sit idle.
    workers <- min(n_cores, n_covs)
    if (isTRUE(verbose)) {
      cat(sprintf("Profiling %d covariates in parallel using %d cores...\n",
                  n_covs, workers))
    }

    cl <- makeCluster(workers)
    on.exit(.msr_stop_cluster(cl), add = TRUE)
    cluster_prep(mod, cl)
    # Send each worker the fit's data once, and stop here if a worker cannot
    # reproduce the main session's likelihood at the estimate. Each task then
    # carries only its covariate index.
    .msr_prepare_workers(cl,
                         payload = .msr_profile_worker_payload(x, list(
                           method = "slice", sigma_seq = sigma_seq, n = n,
                           k_total = k_total)),
                         probe_par = .msr_estimate_par(x),
                         at = "the estimated scales", task = "profile")

    results_try <- try(
      parLapply(cl = cl,
                X = seq_len(n_covs),
                fun = .msr_worker_slice),
      silent = TRUE
    )

    if (inherits(results_try, "try-error")) {
      err_msg <- attr(results_try, "condition")
      if (!is.null(err_msg)) {
        stop("Parallel sigma profiling failed: ",
             conditionMessage(err_msg),
             call. = FALSE)
      }
      stop("Parallel sigma profiling failed due to an unknown error.",
           call. = FALSE)
    }

    results <- results_try
  } else {
    if (!is.null(n_cores) && n_cores > 1 && n_covs == 1 && isTRUE(verbose)) {
      cat("Only one covariate was available; using serial profiling.\n")
    }
    # The slice evaluator computes the kernel columns at the estimates once
    # and recomputes just the profiled column at each value (see
    # .msr_refit_slice_fn()). A refit that fails gives NA rather than the
    # optimizer penalty.
    slice_nll <- .msr_refit_slice_fn(x)
    for (j in seq_len(n_covs)) {
      if (isTRUE(verbose)) {
        cat(sprintf("Profiling '%s' (%d of %d)...\n", covs[j], j, n_covs))
      }
      results[[j]] <- .msr_slice_profile_rows(j, slice_nll, x, sigma_seq, n,
                                              k_total)
    }
  }

  profiles <- do.call(rbind, results)
  rownames(profiles) <- NULL

  out <- .msr_sigma_profile_result(profiles, x, metric, grid_type, sigma_seq,
                                   method, refine, level)

  if (isTRUE(verbose)) cat("Done.\n")

  return(out)
}


# The sigma_profile result. Profile-only elements stay NULL for slices.
.msr_sigma_profile_result <- function(profiles, x, metric, spacing, sigma_grid,
                                      method, refine, level, cutoff = NULL,
                                      ridge = NULL, zero_effect = NULL,
                                      better_optimum = NULL) {
  rownames(profiles) <- NULL
  if (!is.null(ridge)) rownames(ridge) <- NULL
  structure(list(
    profiles = profiles,
    opt_sigma = stats::setNames(x$scale_est$Mean, rownames(x$scale_est)),
    metric = metric, spacing = spacing, sigma_grid = sigma_grid,
    method = method, refine = refine, level = level, cutoff = cutoff,
    ridge = ridge, zero_effect = zero_effect, better_optimum = better_optimum),
    class = "sigma_profile")
}


# Slice evaluator for the refit backend: the negative log-likelihood with
# scale j at `coord` (sigma / unit_conv) and every other scale and shape at
# its estimate, or NA when the refit fails. The kernel columns at the
# estimates are computed once, and only the profiled column is recomputed at
# each value. If that baseline cannot be built (for example, a lean object
# lacks data a covariate needs), each value falls back to a full evaluation.
.msr_refit_slice_fn <- function(x) {
  kernel_inputs <- x$kernel_inputs
  opt_context <- x$opt_context
  kernel <- kernel_inputs$kernel
  covs <- rownames(x$scale_est)
  opt_par <- x$scale_est$Mean / kernel_inputs$unit_conv
  opt_shape <- if (kernel == "expow" && !is.null(x$shape_est)) .msr_shape_values(x)
  base_cov_w <- tryCatch(
    .msr_kernel_cov_w(par = c(opt_par, opt_shape), d_list = kernel_inputs$d_list,
                      cov_df = kernel_inputs$raw_cov, kernel = kernel,
                      opt_context = opt_context),
    error = function(e) NULL)

  function(j, coord) {
    par_i <- opt_par
    par_i[j] <- coord
    par_i <- c(par_i, opt_shape)
    cov_w_i <- NULL
    if (!is.null(base_cov_w)) {
      cov_w_i <- tryCatch({
        col_j <- .msr_kernel_cov_w(par = par_i, d_list = kernel_inputs$d_list,
                                   cov_df = kernel_inputs$raw_cov, kernel = kernel,
                                   opt_context = opt_context, covariates = covs[j])
        cw <- base_cov_w
        cw[, covs[j]] <- col_j[, covs[j]]
        cw
      }, error = function(e) NULL)
    }
    neg_ll <- tryCatch(
      kernel_scale_fn(par = par_i, d_list = kernel_inputs$d_list,
                      cov_df = kernel_inputs$raw_cov, kernel = kernel,
                      fitted_mod = opt_context$fitted_mod, join_by = x$join_by,
                      mod_return = NULL, opt_context = opt_context, cov_w = cov_w_i),
      error = function(e) NA_real_)
    neg_ll <- as.numeric(neg_ll)[1L]
    # kernel_scale_fn() returns a 1e60 penalty for a failed refit.
    if (is.finite(neg_ll) && neg_ll < 1e20) neg_ll else NA_real_
  }
}


# The estimate on the optimizer's scale, as the slice evaluator builds it:
# each sigma divided by unit_conv, then any expow shapes. Parallel profiles
# check their workers here (.msr_prepare_workers()).
.msr_estimate_par <- function(x) {
  ki <- x$kernel_inputs
  par <- x$scale_est$Mean / ki$unit_conv
  if (identical(ki$kernel, "expow") && !is.null(x$shape_est))
    par <- c(par, .msr_shape_values(x))
  par
}


# One covariate's slice on the refit backend: the log-likelihood and AICc at
# each sigma value (map units), with every other scale at its estimate.
# `slice_nll` is the evaluator from .msr_refit_slice_fn(x). The serial path
# and the parallel workers (.msr_worker_slice()) both call this. Stops when
# every refit fails, with the error that a replayed refit reports.
.msr_slice_profile_rows <- function(j, slice_nll, x, sigma_seq, n, k_total) {
  covs <- rownames(x$scale_est)
  unit_conv <- x$kernel_inputs$unit_conv
  ll_vec <- -vapply(sigma_seq, function(s) slice_nll(j, s / unit_conv), numeric(1))

  if (!any(is.finite(ll_vec))) {
    stop(sprintf("Could not profile `%s`: %s", covs[j],
                 .msr_refit_failure_detail(x, j, sigma_seq[1] / unit_conv)),
         call. = FALSE)
  }

  # AICc: -2*LL + 2*K + 2*K*(K+1)/(n-K-1)
  aicc_vec <- if ((n - k_total - 1) > 0) {
    -2 * ll_vec + 2 * k_total + (2 * k_total * (k_total + 1)) / (n - k_total - 1)
  } else {
    rep(NA_real_, length(sigma_seq))
  }

  data.frame(
    variable = covs[j],
    sigma    = sigma_seq,
    LL       = ll_vec,
    AICc     = aicc_vec,
    stringsAsFactors = FALSE
  )
}


# Why every refit failed: replay one with the model returned, so the error
# from the refit (for example, a data object the call cannot find) is shown.
.msr_refit_failure_detail <- function(x, j, coord) {
  ki <- x$kernel_inputs
  par <- x$scale_est$Mean / ki$unit_conv
  par[j] <- coord
  if (ki$kernel == "expow" && !is.null(x$shape_est)) par <- c(par, .msr_shape_values(x))
  tryCatch({
    kernel_scale_fn(par = par, d_list = ki$d_list, cov_df = ki$raw_cov,
                    kernel = ki$kernel, fitted_mod = x$opt_context$fitted_mod,
                    join_by = x$join_by, mod_return = TRUE, opt_context = x$opt_context)
    "All likelihood evaluations returned the optimizer penalty."
  }, error = function(e) conditionMessage(e))
}


# Slice evaluator for the analytic, conditional_logit and joint_mixed
# backends: the negative log-likelihood at log(sigma / unit_conv) `z` for
# scale j, with every other scale at its estimate, or NA when the refit fails.
# On the analytic backends the value carries a "slope" attribute, the exact
# slope of the log-likelihood with respect to log sigma.
.msr_backend_slice_fn <- function(x) {
  f <- if (identical(x$backend, "conditional_logit")) {
    ll <- .msr_clogit_profile_loglik(x)
    function(j, z) -ll(j, z)
  } else if (identical(x$backend, "joint_mixed")) {
    mp <- .msr_mixed_profiler(x)
    function(j, z) mp$at(j, z, reoptimize = FALSE)
  } else {
    pf <- x$profile_fit
    starts <- rbind(pf$par, pf$starts)
    function(j, z) {
      fit <- .msr_analytic_profile_fit(x, j, z, starts, reoptimize = FALSE)
      if (is.null(fit))
        stop("No nuisance fit passed the profile convergence checks.", call. = FALSE)
      structure(fit$value, slope = .msr_analytic_slope(x, j, fit$par))
    }
  }
  function(j, z) {
    v <- tryCatch(f(j, z), error = function(e) NA_real_)
    value <- as.numeric(v)[1L]
    if (!is.finite(value)) return(NA_real_)
    if (!is.null(attr(v, "slope"))) attr(value, "slope") <- attr(v, "slope")
    value
  }
}


# profile_sigma() with method = "profile" or refine = TRUE. Every backend
# evaluates each covariate with .msr_profile_curve(): profile values come from
# the shared point solver (.msr_profile_solver()), slice values from the
# backend's slice evaluator.
.msr_profile_sigma_curves <- function(x, sigma_seq, grid_type, method, refine, level,
                                      metric, verbose, n_cores, n, k_total) {
  covs <- rownames(x$scale_est)
  p <- length(covs)
  unit_conv <- x$kernel_inputs$unit_conv
  clogit <- identical(x$backend, "conditional_logit")
  mixed <- identical(x$backend, "joint_mixed")
  analytic <- .msr_analytic_backend(x)
  profile <- identical(method, "profile")

  if (analytic || clogit || mixed) {
    if (!is.null(n_cores) && n_cores > 1L)
      stop(x$backend, " likelihood profiling is serial.", call. = FALSE)
    if (any(sigma_seq < x$min_D | sigma_seq > x$max_D))
      stop(sprintf(paste0(
        "%s profiles need sigma values within the fitted bounds, %s to %s ",
        "map units. Supply `sigma_values` or `sigma_range` inside them, or ",
        "omit both to profile the whole fitted range."),
        x$backend, format(x$min_D), format(x$max_D)), call. = FALSE)
  }
  if (profile && clogit)
    stop("method = \"profile\" is not available for conditional_logit fits, because ",
         "that backend withholds scale uncertainty. Use method = \"slice\".", call. = FALSE)
  if (profile && p > 1L) {
    hard <- .msr_hard_radius_covariates(x$kernel_inputs$scale_vars,
                                        x$kernel_inputs$kernel, covs)
    if (length(hard))
      stop(sprintf(paste0(
        "method = \"profile\" refits the other scales, which needs smooth kernels, ",
        "but %s %s a hard radius (a landscape metric, an unweighted surface metric, ",
        "or kernel = \"fixed\"), so the likelihood changes in steps. ",
        "Use method = \"slice\"."),
        paste0("`", hard, "`", collapse = ", "), if (length(hard) == 1L) "has" else "have"),
        call. = FALSE)
  }
  value_hat <- x$optim_results$value
  if (!is.numeric(value_hat) || length(value_hat) != 1L || !is.finite(value_hat))
    stop("`x` lacks the fitted log-likelihood that method = \"profile\" and ",
         "refine = TRUE need.", call. = FALSE)
  cutoff <- value_hat + stats::qchisq(level, df = 1) / 2

  solver <- if (profile) .msr_profile_solver(x, cutoff)
  refit <- !(analytic || clogit || mixed)
  coord <- if (refit) function(s) s / unit_conv else function(s) log(s / unit_conv)
  slice_fn <- if (!profile) {
    if (refit) .msr_refit_slice_fn(x) else .msr_backend_slice_fn(x)
  }
  sigma_hat <- if (profile) {
    vapply(seq_len(p), function(j) solver$sigma(solver$par_hat[j]), numeric(1))
  } else x$scale_est$Mean

  # Each covariate runs as two warm chains, one on each side of the estimate,
  # which share nothing but the estimate and the zero-effect fit. Each chain
  # refines with up to 10 added values, so a covariate gains at most 20.
  tasks <- lapply(seq_len(2L * p), function(i)
    list(j = (i + 1L) %/% 2L, side = if (i %% 2L) "lower" else "upper"))
  settings <- list(method = method, sigma_seq = sigma_seq, sigma_hat = sigma_hat,
                   cutoff = cutoff, refine = refine, value_hat = value_hat)

  # Profiles on the default backend can run the zero-effect fits, then the
  # 2p chains, on a PSOCK cluster. Slices stay serial: one refit per value
  # costs less than starting the workers.
  use_parallel <- refit && profile && !is.null(n_cores) && n_cores > 1L
  zeros <- vector("list", p)
  if (use_parallel) {
    workers <- min(n_cores, 2L * p)
    if (isTRUE(verbose))
      cat(sprintf("Profiling %d covariate%s as %d warm chains on %d cores...
",
                  p, if (p == 1L) "" else "s", 2L * p, workers))
    cl <- makeCluster(workers)
    on.exit(.msr_stop_cluster(cl), add = TRUE)
    cluster_prep(x$opt_mod, cl)
    # Send each worker the fit's data once, and stop here if a worker cannot
    # reproduce the main session's likelihood at the estimate. Each worker
    # builds its own point solver (.msr_worker_profile()), and each task then
    # carries only its covariate index, or its chain and zero-effect fit.
    .msr_prepare_workers(cl, payload = .msr_profile_worker_payload(x, settings),
                         probe_par = .msr_estimate_par(x),
                         at = "the estimated scales", task = "profile")
    chains <- try({
      zeros <- parLapply(cl, seq_len(p), .msr_worker_profile_zero)
      for (i in seq_along(tasks)) tasks[[i]]$zero <- zeros[[tasks[[i]]$j]]
      parLapply(cl, tasks, .msr_worker_profile_chain)
    }, silent = TRUE)
    if (inherits(chains, "try-error"))
      stop("Parallel sigma profiling failed: ",
           conditionMessage(attr(chains, "condition")), call. = FALSE)
  } else {
    chains <- vector("list", length(tasks))
    for (i in seq_along(tasks)) {
      j <- tasks[[i]]$j
      if (tasks[[i]]$side == "lower") {
        if (isTRUE(verbose)) cat(sprintf("Profiling '%s' (%d of %d)...
", covs[j], j, p))
        # The model without the covariate: from the estimate on the default
        # backend, and from the stored starts on the analytic backends.
        # (zeros[j] <- list(...) keeps a NULL fit in place.)
        if (profile) zeros[j] <- list(solver$zero(j))
      }
      tasks[[i]]$zero <- zeros[[j]]
      chains[[i]] <- .msr_profile_chain(tasks[[i]], settings, coord,
                                        solver = solver, slice_fn = slice_fn)
    }
  }
  curves <- lapply(seq_len(p), function(j)
    .msr_profile_join(chains[[2L * j - 1L]], chains[[2L * j]]))

  aicc <- function(ll) if (n > k_total + 1) -2 * ll + 2 * k_total +
    2 * k_total * (k_total + 1) / (n - k_total - 1) else rep(NA_real_, length(ll))
  profiles <- do.call(rbind, lapply(seq_len(p), function(j) {
    cv <- curves[[j]]
    if (!any(is.finite(cv$value))) {
      detail <- if (refit) .msr_refit_failure_detail(x, j, coord(sigma_seq[1L])) else
        "every refit failed."
      stop(sprintf("Could not profile `%s`: %s", covs[j], detail), call. = FALSE)
    }
    out <- data.frame(variable = covs[j], sigma = cv$sigma, LL = -cv$value,
                      AICc = aicc(-cv$value), stringsAsFactors = FALSE)
    if (analytic) out$slope <- cv$slope
    if (profile) {
      out$status <- ifelse(is.na(cv$value), "failed",
                           ifelse(cv$usable, "profile", "unconverged"))
      out$verified <- cv$verified
      out$supported <- cv$value < cutoff
    }
    out
  }))

  ridge <- zero_effect <- better <- NULL
  if (profile) {
    # The ridge: every covariate's sigma at each profile solution.
    ridge <- do.call(rbind, lapply(seq_len(p), function(j) {
      cv <- curves[[j]]
      m <- do.call(rbind, lapply(seq_along(cv$par), function(k) {
        par <- cv$par[[k]]
        if (is.null(par) || is.na(cv$value[k])) rep(NA_real_, p) else
          unname(solver$sigmas(par))
      }))
      out <- data.frame(variable = covs[j], sigma = cv$sigma, m,
                        stringsAsFactors = FALSE, check.names = FALSE)
      names(out) <- c("variable", "sigma", covs)
      out
    }))
    zero_effect <- stats::setNames(vapply(curves, function(cv)
      if (is.null(cv$zero)) NA_real_ else -cv$zero$value, numeric(1)), covs)
    # A profile value, or the model without a covariate, that beats the fit
    # by more than 0.001 log-likelihood units means the fit missed its optimum.
    best <- vapply(curves, function(cv) min(c(cv$value, cv$zero$value), na.rm = TRUE),
                   numeric(1))
    better <- stats::setNames(best < value_hat - 1e-3, covs)
    if (any(better))
      warning(sprintf(paste0(
        "profile_sigma() found a log-likelihood %s units higher than the fitted ",
        "model while profiling %s, so the fit missed its optimum. Refit with more ",
        "starting values before you rely on its estimates or intervals."),
        format(signif(max(value_hat - best[better]), 3)),
        paste0("`", covs[better], "`", collapse = ", ")), call. = FALSE)
  }

  out <- .msr_sigma_profile_result(profiles, x, metric, grid_type, sigma_seq,
                                   method, refine, level,
                                   cutoff = if (profile) -cutoff,
                                   ridge = ridge, zero_effect = zero_effect,
                                   better_optimum = better)
  if (isTRUE(verbose)) cat("Done.\n")
  out
}


# One warm chain of .msr_profile_sigma_curves(): the values of covariate
# `task$j` on side `task$side` of the estimate (see .msr_profile_curve()).
# `settings` holds sigma_seq, sigma_hat, cutoff, refine, and value_hat, and
# `coord` converts sigma to the backend's coordinate. A profile passes its
# point `solver`, with the fit of the model without the covariate in
# `task$zero`; a slice passes `slice_fn(j, z)`. The serial path and the
# parallel workers (.msr_worker_profile_chain()) both call this.
.msr_profile_chain <- function(task, settings, coord, solver = NULL,
                               slice_fn = NULL) {
  j <- task$j
  spec <- list(coord = coord, sigma_hat = settings$sigma_hat[j])
  if (!is.null(solver)) {
    spec$solver <- solver
    spec$value_hat <- settings$value_hat
    spec$par_hat <- solver$par_hat
    spec$zero <- task$zero
  } else {
    spec$slice_nll <- function(z) slice_fn(j, z)
  }
  .msr_profile_curve(j, settings$sigma_seq, spec, settings$cutoff,
                     refine = settings$refine, max_added = 10L, side = task$side)
}


#' Plot a Sigma Profile
#'
#' Draws one panel per covariate from a [profile_sigma()] result. Each panel
#' plots AICc or the log-likelihood (whichever `metric` was chosen in
#' [profile_sigma()]) against sigma, with points at the evaluated values and a
#' dashed red vertical line at the estimated sigma.
#'
#' @param x A `sigma_profile` object from [profile_sigma()].
#' @param smooth Logical. When the profile has exact slopes (the `slope`
#'   column from the analytic backends), join the values with cubic segments
#'   that match each slope instead of straight lines. Default: `TRUE`.
#' @param ... Not used.
#'
#' @return A named list of `ggplot` objects, one per covariate, returned
#'   invisibly. Each plot is printed as a side effect. Modify a stored plot
#'   and print it again to customize it.
#'
#' @details
#' **How to read the plot.** The x-axis is sigma in map units, and the
#' y-axis is AICc (lower is better) or the log-likelihood (higher is better).
#' A clear trough in AICc, or peak in log-likelihood, at the dashed line means
#' the data identify the scale of effect well. A flat curve means many
#' scales fit about equally well. For a profile from
#' `profile_sigma(method = "profile")`, a dotted horizontal line marks the
#' cutoff: sigma values above it in log-likelihood (or below it in AICc,
#' which sits `qchisq(level, 1)` above the minimum) are supported. Values
#' whose refit failed are left out. On the analytic backends, the curve
#' between values is a cubic that matches the exact slope at each value, so a
#' coarse grid still draws the peak and bends closely. Where the values rise
#' or fall steadily, the cubic is kept from overshooting them. Otherwise,
#' points are joined with straight lines, so a hard-radius covariate's
#' stepped likelihood is not shown between grid values. See
#' [profile_sigma()] for how the values are computed.
#'
#' @seealso [profile_sigma()]
#'
#' @examples
#' ## A stored profile from the Quick Start fit (two covariates, 15 values each)
#' prof <- readRDS(system.file("extdata", "cache-quickstart.rds",
#'                             package = "multiScaleR"))$prof
#' # One AICc panel each for land1 and land2. AICc is lowest near the
#' # estimated sigma (dashed line)
#' p <- plot(prof)
#'
#' # The stored ggplot objects can be modified and drawn again
#' p$land1 + ggplot2::labs(x = "sigma (m)")
#'
#' @export
#' @method plot sigma_profile
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_vline geom_hline geom_point xlab ylab ggtitle
#' @importFrom cowplot theme_cowplot
plot.sigma_profile <- function(x, smooth = TRUE, ...) {

  if (!inherits(x, "sigma_profile")) {
    stop("`x` must be a `sigma_profile` object.", call. = FALSE)
  }
  validate_scalar_logical(smooth, "smooth")

  profiles  <- x$profiles
  opt_sigma <- x$opt_sigma
  metric    <- x$metric
  covs      <- names(opt_sigma)

  y_col  <- if (metric == "LL") "LL" else "AICc"
  y_label <- if (metric == "LL") "Log-likelihood" else "AICc"

  # A true profile also draws its cutoff: the log-likelihood qchisq(level, 1)/2
  # below the fitted maximum, or the AICc qchisq(level, 1) above it (every
  # point shares the same parameter count).
  cutoff_ll <- if (identical(x$method, "profile") && is.numeric(x$cutoff) &&
                   length(x$cutoff) == 1L && is.finite(x$cutoff)) x$cutoff

  plot_list <- lapply(covs, function(v) {
    df <- profiles[profiles$variable == v, ]

    y_vals <- df[[y_col]]
    df$y_val <- y_vals
    # Values whose refit failed are NA and are left out of the drawing.
    df <- df[is.finite(df$y_val), , drop = FALSE]

    # With exact slopes (analytic backends), join the values with cubic
    # segments that match each slope; otherwise with straight lines.
    line_df <- df
    if (smooth && "slope" %in% names(df) && any(is.finite(df$slope)) && nrow(df) > 1L) {
      m <- if (metric == "LL") df$slope else -2 * df$slope
      curve <- .msr_hermite_curve(log(df$sigma), df$y_val, m)
      line_df <- data.frame(sigma = exp(curve$x), y_val = curve$y)
    }

    p <- ggplot(df, aes(x = sigma, y = y_val)) +
      geom_line(data = line_df, linewidth = 1) +
      geom_point(size = 2) +
      geom_vline(xintercept = opt_sigma[v],
                 linetype = "dashed",
                 color = "red",
                 linewidth = 0.8)
    if (!is.null(cutoff_ll) && nrow(df)) {
      y_cut <- if (metric == "LL") cutoff_ll else {
        ref <- df[is.finite(df$LL) & is.finite(df$AICc), , drop = FALSE]
        if (nrow(ref)) -2 * cutoff_ll + ref$AICc[1L] + 2 * ref$LL[1L] else NA_real_
      }
      if (is.finite(y_cut))
        p <- p + geom_hline(yintercept = y_cut, linetype = "dotted",
                            color = "grey30", linewidth = 0.7)
    }
    p <- p +
      xlab(expression(sigma)) +
      ylab(y_label) +
      ggtitle(v) +
      theme_cowplot()

    p
  })

  names(plot_list) <- covs
  lapply(plot_list, print)
  invisible(plot_list)
}

utils::globalVariables(c("sigma", "y_val"))


# Dense points of a piecewise cubic Hermite curve through (x, y) with slopes
# m (dy/dx). An interval whose slopes keep one sign uses the Fritsch-Carlson
# limits, so the curve does not overshoot between monotone values; an
# interval whose slopes change sign holds a turning point and keeps its exact
# slopes. Intervals without both slopes are straight lines.
.msr_hermite_curve <- function(x, y, m, n = 25L) {
  out_x <- x[1L]
  out_y <- y[1L]
  t <- seq(0, 1, length.out = n)[-1L]
  for (i in seq_len(length(x) - 1L)) {
    h <- x[i + 1L] - x[i]
    m0 <- m[i]
    m1 <- m[i + 1L]
    if (!is.finite(m0) || !is.finite(m1) || h <= 0) {
      out_x <- c(out_x, x[i + 1L])
      out_y <- c(out_y, y[i + 1L])
      next
    }
    s <- (y[i + 1L] - y[i]) / h
    if (m0 * m1 >= 0) {
      if (s == 0) {
        m0 <- m1 <- 0
      } else {
        if (sign(m0) != sign(s)) m0 <- 0
        if (sign(m1) != sign(s)) m1 <- 0
        r <- (m0 / s)^2 + (m1 / s)^2
        if (r > 9) {
          m0 <- 3 * m0 / sqrt(r)
          m1 <- 3 * m1 / sqrt(r)
        }
      }
    }
    h00 <- 2 * t^3 - 3 * t^2 + 1
    h10 <- t^3 - 2 * t^2 + t
    h01 <- -2 * t^3 + 3 * t^2
    h11 <- t^3 - t^2
    out_x <- c(out_x, x[i] + t * h)
    out_y <- c(out_y, h00 * y[i] + h10 * h * m0 + h01 * y[i + 1L] + h11 * h * m1)
  }
  list(x = out_x, y = out_y)
}


# Build a profile function for a conditional_logit fit. The fitted result
# keeps only prediction state, so rebuild the conditional-logit contract from
# the original model and inputs. The returned function gives the native
# coxph() log-likelihood, with coefficients refit, at log(sigma / unit_conv)
# `z` for scale `j` and every other scale at its estimate.
.msr_clogit_profile_loglik <- function(x) {
  inputs <- x$kernel_inputs
  inputs$min_D <- x$min_D
  inputs$max_D <- x$max_D
  engine <- x$profile_fit$control$kernel_engine
  if (is.null(engine)) engine <- "reference"
  contract <- .msr_clogit_contract(x$fitted_mod_original, inputs, engine)
  kp_hat <- unname(x$profile_fit$par)
  function(j, z) {
    kp <- kp_hat
    kp[j] <- z
    as.numeric(stats::logLik(.msr_clogit_native(contract, kp)))
  }
}
