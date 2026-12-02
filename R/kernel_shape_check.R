# Distance-ring check of a fitted kernel's shape (experimental).
#
# For one kernel-mean covariate of a refit-backend glm() fit, the check
# rebuilds each point's mean raster value in equal-width distance rings from
# the bins that kernel_prep() stores, fits a penalized distributed lag over
# those rings with mgcv, and compares the lag curve with the ring weights the
# fitted kernel implies. The formal comparison is an augmented
# likelihood-ratio test: the kernel model plus its own tangent directions
# against the same model plus `k_test` lag directions. Design and simulation
# evidence: the lit-scan item 1 notes (DESIGN.md), 2026-12-01.

#' Check the Shape of a Fitted Kernel (Experimental)
#'
#' @description
#' **Experimental.** `kernel_shape_check()` is new. Its arguments and output
#' may change in a later release without a deprecation period.
#'
#' A kernel assumes one shape for how influence fades with distance: a
#' Gaussian bell, a negative exponential, or an exponential power curve. The
#' scale `sigma` stretches that shape, but it cannot change it.
#' `kernel_shape_check()` asks whether the data agree with the fitted shape. It
#' splits each point's buffer into rings of equal width, takes the mean raster
#' value in every ring, and fits a smooth curve that gives each ring its own
#' weight. The function then tests the fitted kernel against that curve and
#' plots the two together.
#'
#' @param fit A fitted `multiScaleR` object from [multiScale_optim()] with the
#'   default `backend = "refit"`. Its model must be a [stats::glm()] fit with a
#'   Poisson, binomial, or Gaussian family, and its inputs must come from
#'   [kernel_prep()] with `bin = TRUE` (the default) and a `"gaussian"`,
#'   `"exp"`, or `"expow"` kernel.
#' @param covariate Character. The name of one optimized kernel-mean
#'   covariate, a row of `fit$scale_est`. Landscape metrics, surface metrics,
#'   and `kernel = "fixed"` covariates cannot be checked. Default: `NULL`, the
#'   first optimized kernel-mean covariate.
#' @param n_rings Whole number, at least 8. Number of rings of equal width
#'   between the point and the farthest prepared cell. Default: `32`. Fewer
#'   than 32 rings are not recommended. In simulations, 16 rings rejected a
#'   correctly specified Gaussian kernel at a rate of 0.095 (19 of 200 fits at
#'   the 0.05 level), and the cause was not found, so the function warns. With
#'   64 rings, power and band coverage were about the same as with 32, at a
#'   higher cost.
#' @param k Whole number, at least 4. Number of P-spline basis functions for
#'   the lag curve. Its smoothness is chosen by REML, so `k` sets only how
#'   wiggly the curve may become. It is capped at `n_rings - 1`. Default:
#'   `20`.
#' @param k_test Whole number from 4 to `n_rings`. Number of lag directions
#'   (cubic B-spline curves over distance) that the likelihood-ratio test adds
#'   to the kernel model. The test was calibrated with the default, `5`.
#' @param level Confidence level of the pointwise band around the lag curve.
#'   Default: `0.95`.
#'
#' @return A list of class `msr_kernel_shape_check` with these elements:
#' * `covariate`, `kernel`: the covariate checked and the fitted kernel.
#' * `sigma`, `shape`: the fitted sigma in map units and, for
#'   `kernel = "expow"`, the fitted shape (otherwise `NA`).
#' * `curve`: a data frame with one row per ring.
#'   - `distance`: the ring's mean cell distance from the point, in map units.
#'   - `ring_weight`: the lag curve. It is the ring's share of the landscape
#'     effect per unit distance, on the link scale of the model and per unit
#'     of the raw (unstandardized) raster value. Raising the raster by one
#'     unit throughout a ring changes the linear predictor by `ring_weight`
#'     times the ring width.
#'   - `lower`, `upper`: the pointwise band at `level`.
#'   - `kernel_weight`: the same quantity implied by the fitted kernel.
#'   - `cells`: the mean number of raster cells in the ring per point.
#'
#'   Multiply `ring_weight` by `settings$ring_width / cells` to get the
#'   weight per cell, which is the kernel's shape itself.
#' * `tests`: a data frame with two rows. `"augmented LRT"` holds the test
#'   statistic, its degrees of freedom, and its p-value. `"AIC(kernel) -
#'   AIC(lag)"` holds the AIC contrast in `statistic`. A positive contrast
#'   favors the lag curve. It is descriptive only.
#' * `outside_band`: the share of rings where the kernel's curve lies outside
#'   the band.
#' * `last_ring_excludes_zero`: `TRUE` when the band at the outermost ring
#'   excludes zero, a sign that weight may continue past `max_D`.
#' * `lag_edf`: the effective degrees of freedom of the lag curve.
#' * `loglik`: log-likelihoods of the kernel model with its tangent
#'   directions (`kernel`) and of that model plus the lag directions
#'   (`augmented`). The first equals `logLik(fit$opt_mod)` up to the
#'   optimizer's tolerance.
#' * `n_obs`, `level`, and `settings` (`n_rings`, `k` after the cap,
#'   `k_test`, `outer_radius` and `ring_width` in map units).
#'
#' @details
#' # How the check works
#'
#' The distance bins that [kernel_prep()] stores hold, for each point, the sum
#' and count of raster cells at each distance. The check merges them into
#' `n_rings` rings and takes each ring's mean raster value. It then fits a
#' *distributed lag* over distance: a regression in which every ring's mean
#' gets its own coefficient, and the coefficients follow a smooth curve in
#' distance (a P-spline whose smoothness is chosen by REML, fitted with
#' `mgcv`). The curve is free to rise, fall, or change sign. Every other term
#' of the model (other covariates at their fitted scales, factors, offsets,
#' and prior weights) enters unchanged, so the check is conditional on them.
#'
#' **Ring weights.** A ring far from the point holds more cells than a ring
#' near it. Even a kernel whose weight per cell falls steadily with distance
#' therefore gives most of its total weight to rings at intermediate
#' distances. The curve reports each ring's total weight per unit distance,
#' which is what the response feels. For a Gaussian kernel it rises from
#' zero, peaks near sigma, and falls away. Summed over rings, the weights
#' times the ring width give `beta / sd`, the model coefficient divided by
#' the standard deviation used to standardize the covariate. That is the
#' change in the linear predictor for a one-unit rise of the raster
#' everywhere within the rings.
#'
#' **The test.** The null model is the fitted kernel model plus the
#' directions in which the kernel can still move: the derivatives of the
#' kernel mean with respect to log sigma, and log shape for `"expow"`. The
#' alternative adds `k_test` lag directions, cubic B-spline curves over
#' distance applied to the ring means. Twice the log-likelihood gain is
#' compared with a chi-square distribution whose degrees of freedom equal the
#' number of directions added (usually `k_test`). The kernel's own directions
#' make the null model nested in the alternative and account for sigma having
#' been estimated. In simulations of 6000 correctly specified Poisson fits
#' with 100 to 1000 points, the test rejected at a rate of 0.044 (Monte Carlo
#' SE 0.003) at the 0.05 level. It held its size with buffers cut by the
#' raster edge, with a second, correlated landscape covariate, and with binary
#' responses.
#'
#' **The AIC contrast** compares the fitted model, charged one parameter for
#' sigma (two for `"expow"`), with the penalized lag model at its effective
#' degrees of freedom. Read it as a description only. With correctly
#' specified kernels, `AIC(kernel) - AIC(lag) > 2` occurred at rates of 0.023
#' to 0.138 in the same simulations.
#'
#' # How to read the output
#'
#' A small p-value says that the lag curve explains the response better than
#' any small change of the fitted kernel can, so the kernel's shape is not
#' adequate. Then let the curve tell you what to fit next:
#'
#' * **A second hump, or a sign change:** one layer may act at two scales.
#'   Enter it twice under two names and fit each copy its own scale, as
#'   `vignette("v09-estimates-and-intervals", package = "multiScaleR")` shows.
#' * **A single hump that rises and falls more sharply or more gradually than
#'   the kernel's:** the weight per cell falls with distance, at a different
#'   rate. Refit with `kernel = "expow"`, which includes the Gaussian kernel
#'   (shape 2) and the negative exponential (shape 1), and compare the fits
#'   with [aic_tab()] or a likelihood-ratio test on one degree of freedom.
#'   That test is the stronger tool for this case.
#' * **Weight that has not faded by the last ring** (`last_ring_excludes_zero`
#'   is `TRUE`): the influence may extend past `max_D`. Check
#'   `diagnostics(fit)$max_distance`, then prepare the inputs again with a
#'   larger `max_D` and refit.
#'
#' A p-value that is not small, with the kernel's curve inside the band, means
#' the data give no reason to doubt the shape. It does not prove the shape
#' right. On smooth rasters, neighboring rings hold nearly the same values,
#' and kernels of one family become hard to tell apart.
#'
#' # Limits
#'
#' * The band is pointwise, from the `mgcv` Bayesian covariance matrix. It
#'   under-covered on smooth rasters and with few points (coverage of 0.52 to
#'   0.97 on a coarse-grained simulated layer), so read it as a guide.
#' * When the kernel is right, the lag curve is noisier than the kernel's own
#'   curve (relative root mean square error 0.118 against 0.045 with 1000
#'   points). It is a check, not a better estimate. When the kernel passes,
#'   report the kernel.
#' * The check needs data. As a rough guide for Poisson counts (mean count
#'   about 3, standardized slope 0.6), 80% power needs the best kernel of the
#'   wrong shape to miss more than about 11 / n of the true covariate's
#'   variance, where n is the number of points. On smooth rasters a kernel of
#'   the wrong shape often misses far less.
#' * The check is conditional on every other term. Two copies of one layer
#'   share the same ring means, so run it on a model with one copy.
#' * Only `stats::glm()` fits from the refit backend are supported. Other
#'   providers need their own likelihood in the check and their own
#'   evaluation.
#'
#' The check costs little: under a second for 32 rings and up to 2000 points
#' in the evaluation, small next to fitting and comparing kernels.
#'
#' @references
#' Baek, J., Sánchez, B. N., Berrocal, V. J., & Sanchez-Vaznaugh, E. V.
#' (2016). Distributed lag models: Examining associations between the built
#' environment and health. *Epidemiology*, 27(1), 116-124.
#' \doi{10.1097/EDE.0000000000000396}
#'
#' @seealso [plot.msr_kernel_shape_check()], [multiScale_optim()],
#'   [profile_sigma_pair()], [kernel_dist()], [diagnostics()],
#'   `vignette("v09-estimates-and-intervals", package = "multiScaleR")`.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("mgcv", quietly = TRUE)) {
#'   # Counts that rise with habitat near each site (sigma 25 m) and fall with
#'   # it farther out (sigma 120 m), fitted with a single Gaussian kernel
#'   rs  <- sim_rast(dim = 100, resolution = 10, user_seed = 11)
#'   two <- c(rs$cont1, rs$cont1)
#'   names(two) <- c("near", "far")
#'   sim <- sim_dat(alpha = 1, beta = c(0.6, -0.5), kernel = "gaussian",
#'                  type = "count", n_points = 200, raster_stack = two,
#'                  sigma = c(25, 120), max_D = 250, user_seed = 22)
#'   hab <- rs$cont1
#'   names(hab) <- "hab"
#'   inputs <- kernel_prep(pts = sim$pts, raster_stack = hab, max_D = 250,
#'                         kernel = "gaussian", verbose = FALSE)
#'   start <- glm(y ~ hab, family = poisson(),
#'                data = data.frame(y = sim$obs, inputs$kernel_dat))
#'   fit <- multiScale_optim(start, inputs, n_cores = 1, verbose = FALSE)
#'
#'   check <- kernel_shape_check(fit, "hab")
#'   check         # test, AIC contrast, and share of rings outside the band
#'   plot(check)   # lag curve and band against the fitted kernel's curve
#' }
#' }
#'
#' @export
kernel_shape_check <- function(fit,
                               covariate = NULL,
                               n_rings = 32,
                               k = 20,
                               k_test = 5,
                               level = 0.95) {
  .msr_stop_bayes_fit(fit, "kernel_shape_check")
  if (!inherits(fit, "multiScaleR"))
    stop("`fit` must be a fitted `multiScaleR` object from multiScale_optim().",
         call. = FALSE)
  validate_scalar_numeric(n_rings, "n_rings", lower = 8, integerish = TRUE)
  validate_scalar_numeric(k, "k", lower = 4, integerish = TRUE)
  validate_scalar_numeric(k_test, "k_test", lower = 4, integerish = TRUE)
  validate_scalar_numeric(level, "level", lower = 0, upper = 1,
                          inclusive_lower = FALSE, inclusive_upper = FALSE)
  n_rings <- as.integer(n_rings)
  k <- as.integer(k)
  k_test <- as.integer(k_test)
  if (k_test > n_rings)
    stop("`k_test` must not exceed `n_rings`.", call. = FALSE)
  if (n_rings < 32L)
    warning("With fewer than 32 rings, the test rejected a correct kernel ",
            "too often in simulations (16 rings: 0.095 at the 0.05 level). ",
            "Use n_rings = 32 or more.", call. = FALSE)

  if (!is.null(fit$backend) && !identical(fit$backend, "refit"))
    stop("kernel_shape_check() supports fits from the default backend = ",
         "\"refit\"; this fit used the \"", fit$backend, "\" backend.",
         call. = FALSE)
  if (!requireNamespace("mgcv", quietly = TRUE))
    stop("kernel_shape_check() needs the 'mgcv' package. Install it with ",
         "install.packages(\"mgcv\").", call. = FALSE)
  if (!requireNamespace("splines", quietly = TRUE))
    stop("kernel_shape_check() needs the 'splines' package, which ships ",
         "with R.", call. = FALSE)

  # The model: plain stats::glm() fits with a full likelihood only. Subclasses
  # such as MASS::glm.nb() ("negbin") or mgcv::gam() ("gam") are refused.
  mod <- fit$opt_mod
  if (!identical(class(mod), c("glm", "lm")))
    stop("kernel_shape_check() supports models fitted by stats::glm() only; ",
         "`fit$opt_mod` has class \"", class(mod)[1L], "\". Negative ",
         "binomial, mixed, occupancy, and other models need their own ",
         "likelihood in the check and are not supported yet.", call. = FALSE)
  fam <- mod$family
  if (!fam$family %in% c("poisson", "binomial", "gaussian"))
    stop("kernel_shape_check() supports the poisson, binomial, and gaussian ",
         "families; the model uses the ", fam$family, " family.",
         call. = FALSE)

  ki <- fit$kernel_inputs
  b <- ki$binned
  if (is.null(b) || is.null(b$vsum))
    stop("The fit has no distance bins. Prepare the inputs with ",
         "kernel_prep(bin = TRUE), the default, and refit.", call. = FALSE)
  kern <- ki$kernel
  if (!kern %in% c("gaussian", "exp", "expow"))
    stop("The check applies to the gaussian, exp, and expow kernels; this ",
         "fit uses kernel = \"", kern, "\".", call. = FALSE)
  if (!is.null(fit$join_by))
    stop("The check needs one model row per prepared point, so fits that ",
         "use `join_by` are not supported.", call. = FALSE)

  candidates <- intersect(rownames(fit$scale_est), b$covariates)
  if (!length(candidates))
    stop("`fit` has no optimized kernel-mean covariate with distance bins. ",
         "Landscape metrics, surface metrics, and kernel = \"fixed\" ",
         "covariates cannot be checked.", call. = FALSE)
  if (is.null(covariate)) covariate <- candidates[1L]
  if (!is.character(covariate) || length(covariate) != 1L ||
      is.na(covariate) || !covariate %in% candidates)
    stop("`covariate` must name one optimized kernel-mean covariate of ",
         "`fit`: ", paste0("`", candidates, "`", collapse = ", "), ".",
         call. = FALSE)

  # The lag curve replaces the covariate's linear main effect, so the
  # covariate must enter the model there and nowhere else (no interaction,
  # transformation, polynomial, or offset built from it).
  tt <- stats::terms(mod)
  if (!identical(attr(tt, "intercept"), 1L))
    stop("The check needs a model with an intercept.", call. = FALSE)
  vars <- as.list(attr(tt, "variables"))[-1L]
  uses <- vapply(vars, function(v) covariate %in% all.vars(v), logical(1))
  plain <- vapply(vars, function(v) identical(v, as.name(covariate)), logical(1))
  fac <- attr(tt, "factors")
  in_terms <- if (sum(plain) == 1L && length(fac))
    colnames(fac)[fac[which(plain), ] > 0] else character(0)
  if (any(uses & !plain) || !identical(in_terms, covariate))
    stop("`", covariate, "` must enter the model once, as a linear main ",
         "effect. The check does not cover interactions or transformations ",
         "of the checked covariate, such as `", covariate, ":x`, `I(",
         covariate, "^2)`, or `poly(", covariate, ", 2)`.", call. = FALSE)

  X <- stats::model.matrix(mod)
  y <- mod$y
  if (is.null(y))
    stop("The model does not store its response. Refit it with ",
         "glm(..., y = TRUE), the default.", call. = FALSE)
  n <- length(y)
  wts <- mod$prior.weights
  off <- mod$offset
  if (is.null(off)) off <- rep(0, n)
  coefs <- stats::coef(mod)
  beta <- coefs[[covariate]]
  if (!is.finite(beta))
    stop("The model's coefficient for `", covariate, "` is not estimable.",
         call. = FALSE)
  # Other columns of the model enter both comparisons unchanged; columns the
  # model could not estimate (aliased) are left out.
  other <- setdiff(colnames(X), c("(Intercept)", covariate,
                                  names(coefs)[is.na(coefs)]))
  Z <- X[, other, drop = FALSE]

  # Binned rows behind the model rows: the complete-case rows the refit used
  # (complete_idx), in model order, or every prepared point.
  idx <- fit$opt_context$complete_idx
  if (is.null(idx)) idx <- seq_len(b$n_points)
  if (length(idx) != n || anyNA(idx) || any(idx < 1L) || any(idx > b$n_points))
    stop("The check needs one model row per prepared point, and the rows of ",
         "this model could not be matched to the points.", call. = FALSE)
  V <- b$vsum[[covariate]][idx, , drop = FALSE]  # sums of finite cell values
  C <- b$csum[[covariate]][idx, , drop = FALSE]  # counts of finite cells
  d <- b$bin_rep                                 # bin distances / unit_conv
  unit_conv <- ki$unit_conv

  # Kernel mean at a scale given in the bins' units (map units / unit_conv),
  # exactly as the refit computed it.
  sigma <- fit$scale_est[covariate, "Mean"]
  shape <- if (identical(kern, "expow")) fit$shape_est[covariate, "Mean"] else NULL
  s0 <- sigma / unit_conv
  kmean <- function(s, sh) {
    w <- .msr_kernel_shape_weight(d, s, sh, kern)
    as.numeric(V %*% w) / as.numeric(C %*% w)
  }
  x_hat <- kmean(s0, shape)
  if (any(!is.finite(x_hat)))
    stop("At least one point has no raster cells with weight at the fitted ",
         "scale.", call. = FALSE)

  # Guard the row mapping: the model's column must be this kernel mean,
  # standardized as the refit standardized it.
  mu_x <- fit$scl_params$mean[[covariate]]
  sd_x <- fit$scl_params$sd[[covariate]]
  if (!is.numeric(mu_x) || !is.numeric(sd_x) || !is.finite(mu_x) ||
      !is.finite(sd_x) || sd_x <= 0)
    stop("`fit` lacks the standardization of `", covariate, "`.",
         call. = FALSE)
  z_model <- X[, covariate]
  if (max(abs((x_hat - mu_x) / sd_x - z_model)) >
      1e-6 * max(1, max(abs(z_model))))
    stop("The model's `", covariate, "` column does not match the binned ",
         "kernel mean at the fitted scale, so the model rows could not be ",
         "matched to the prepared points.", call. = FALSE)

  # Equal-width rings from 0 to the farthest bin that holds cells.
  d_map <- d * unit_conv
  bin_cells <- colSums(C)
  outer <- max(d_map[bin_cells > 0])
  if (!is.finite(outer) || outer <= 0)
    stop("The distance bins hold no cells beyond the point itself.",
         call. = FALSE)
  edges <- seq(0, outer * (1 + 1e-9), length.out = n_rings + 1L)
  width <- diff(edges)
  ring <- findInterval(d_map, edges, rightmost.closed = TRUE, all.inside = TRUE)
  G <- matrix(0, length(d_map), n_rings)
  G[cbind(seq_along(d_map), ring)] <- 1
  Vr <- V %*% G
  Cr <- C %*% G
  nbar <- colMeans(Cr)
  if (any(nbar <= 0))
    stop("At least one ring holds no raster cells. Use fewer rings, or ",
         "prepare the inputs with more distance bins (`nbins` in ",
         "kernel_prep()).", call. = FALSE)
  m <- Vr / Cr
  m[!is.finite(m)] <- NA_real_
  # A ring without cells for a point (raster edge, missing cells) takes the
  # mean of the nearest ring outward, or inward at the outer edge.
  if (anyNA(m)) {
    for (r in rev(seq_len(n_rings - 1L))) {
      na <- is.na(m[, r])
      if (any(na)) m[na, r] <- m[na, r + 1L]
    }
    for (r in seq_len(n_rings)[-1L]) {
      na <- is.na(m[, r])
      if (any(na)) m[na, r] <- m[na, r - 1L]
    }
  }
  # Ring distance: the count-weighted mean distance of its cells.
  dr <- as.numeric(crossprod(G, bin_cells * d_map)) /
    as.numeric(crossprod(G, bin_cells))
  # Per-cell parameterization: the lag model is sum_r f(d_r) * nbar_r * m_ir,
  # so f() is the weight per cell, the kernel's shape itself.
  Lm <- sweep(m, 2L, nbar, "*")
  Dm <- matrix(dr, n, n_rings, byrow = TRUE)

  # Penalized distributed lag (mgcv linear functional term), with the other
  # model terms, offset, and prior weights as in the fitted model.
  k_use <- min(k, n_rings - 1L)
  dat <- list(y = y, Dm = Dm, Lm = Lm, off = off, wts = wts)
  rhs <- bquote(s(Dm, by = Lm, bs = "ps", k = .(k_use)) + offset(off))
  if (ncol(Z)) {
    dat$Z <- Z
    rhs <- bquote(.(rhs) + Z)
  }
  lag_formula <- eval(bquote(y ~ .(rhs)))
  lag <- tryCatch(
    mgcv::gam(lag_formula, data = dat, family = fam, weights = wts,
              method = "REML"),
    error = function(e) stop("The distributed lag model could not be fitted: ",
                             conditionMessage(e), call. = FALSE))
  sm <- lag$smooth[[1L]]
  ix <- sm$first.para:sm$last.para
  Xp <- mgcv::PredictMat(sm, data.frame(Dm = dr, Lm = 1))
  f_cell <- as.numeric(Xp %*% stats::coef(lag)[ix])
  se_cell <- sqrt(pmax(rowSums((Xp %*% lag$Vp[ix, ix, drop = FALSE]) * Xp), 0))
  q <- stats::qnorm(1 - (1 - level) / 2)
  dens <- nbar / width  # cells per unit distance

  # Ring weights the fitted kernel implies: beta / sd(x) times the share of
  # the kernel's total weight (cell counts included) that falls in each ring.
  w_bin <- .msr_kernel_shape_weight(d, s0, shape, kern)
  cbar <- colMeans(C)
  pi_r <- as.numeric(crossprod(G, w_bin * cbar)) / sum(w_bin * cbar)
  kernel_weight <- (beta / sd_x) * pi_r / width

  # Augmented likelihood-ratio test. The null holds the fitted kernel mean
  # and its derivatives with respect to log sigma (and log shape), which span
  # the directions the kernel can move; the alternative adds k_test lag
  # directions, so the null is nested whatever the kernel's shape.
  h <- 1e-4
  dx <- cbind((kmean(s0 * exp(h), shape) - kmean(s0 * exp(-h), shape)) / (2 * h))
  if (identical(kern, "expow"))
    dx <- cbind(dx, (kmean(s0, shape * exp(h)) - kmean(s0, shape * exp(-h))) /
                  (2 * h))
  B <- splines::bs(dr, df = k_test, intercept = TRUE,
                   Boundary.knots = c(0, outer))
  Lk <- Lm %*% B
  Lk <- sweep(Lk, 2L, pmax(apply(Lk, 2L, stats::sd), 1e-300), "/")
  X0 <- cbind(1, x_hat, dx, Z)
  f0 <- .msr_shape_glm_loglik(X0, y, wts, off, fam)
  f1 <- .msr_shape_glm_loglik(cbind(X0, Lk), y, wts, off, fam)
  if (!f0$converged || !f1$converged)
    warning("A model fit in the likelihood-ratio test did not converge, so ",
            "treat the test with caution.", call. = FALSE)
  statistic <- max(2 * (f1$loglik - f0$loglik), 0)
  df <- f1$rank - f0$rank
  p_value <- if (df > 0) stats::pchisq(statistic, df, lower.tail = FALSE) else NA_real_
  # AIC contrast (descriptive): the fitted model is charged for sigma (and
  # shape); the lag model for its effective degrees of freedom.
  aic_diff <- (stats::AIC(mod) + 2 * (1 + identical(kern, "expow"))) -
    stats::AIC(lag)

  curve <- data.frame(distance = dr,
                      ring_weight = f_cell * dens,
                      lower = (f_cell - q * se_cell) * dens,
                      upper = (f_cell + q * se_cell) * dens,
                      kernel_weight = kernel_weight,
                      cells = nbar)
  out <- list(
    covariate = covariate,
    kernel = kern,
    sigma = sigma,
    shape = if (is.null(shape)) NA_real_ else shape,
    curve = curve,
    tests = data.frame(test = c("augmented LRT", "AIC(kernel) - AIC(lag)"),
                       statistic = c(statistic, aic_diff),
                       df = c(df, NA_real_),
                       p_value = c(p_value, NA_real_)),
    outside_band = mean(kernel_weight < curve$lower | kernel_weight > curve$upper),
    last_ring_excludes_zero = curve$lower[n_rings] > 0 || curve$upper[n_rings] < 0,
    lag_edf = sum(lag$edf[ix]),
    loglik = c(kernel = f0$loglik, augmented = f1$loglik),
    n_obs = n,
    level = level,
    settings = list(n_rings = n_rings, k = k_use, k_test = k_test,
                    outer_radius = outer, ring_width = width[[1L]])
  )
  class(out) <- "msr_kernel_shape_check"
  out
}


# Log-likelihood and rank of a glm on design X, as logLik.glm() reports it
# (p - aic / 2, with one more parameter for the Gaussian dispersion).
.msr_shape_glm_loglik <- function(X, y, w, off, family) {
  g <- suppressWarnings(stats::glm.fit(X, y, weights = w, offset = off,
                                       family = family))
  list(loglik = g$rank + identical(family$family, "gaussian") - g$aic / 2,
       rank = g$rank,
       converged = isTRUE(g$converged))
}


#' @rdname kernel_shape_check
#' @param x A `msr_kernel_shape_check` object, for `print()`.
#' @param ... Not used.
#' @export
print.msr_kernel_shape_check <- function(x, ...) {
  lrt <- x$tests[1L, ]
  cat("Kernel shape check (experimental)\n")
  cat("  Covariate `", x$covariate, "`: ", x$kernel, " kernel, sigma = ",
      format(signif(x$sigma, 4)),
      if (!is.na(x$shape)) paste0(", shape = ", format(signif(x$shape, 3))),
      " (map units)\n", sep = "")
  cat("  Lag curve: ", x$settings$n_rings, " rings out to ",
      format(signif(x$settings$outer_radius, 4)), " (map units), effective df ",
      format(round(x$lag_edf, 1), nsmall = 1), ", ", x$n_obs, " observations\n",
      sep = "")
  if (is.na(lrt$p_value)) {
    cat("  Augmented likelihood-ratio test: not available (the lag directions ",
        "add nothing to the kernel model)\n", sep = "")
  } else {
    p_text <- format.pval(lrt$p_value, digits = 3)
    p_text <- if (startsWith(p_text, "<")) paste("p", sub("^<", "< ", p_text)) else
      paste("p =", p_text)
    cat("  Augmented likelihood-ratio test: chi-square = ",
        format(round(lrt$statistic, 2), nsmall = 2), " on ", lrt$df,
        " df, ", p_text, "\n", sep = "")
  }
  cat("  AIC(kernel) - AIC(lag model) = ",
      format(round(x$tests$statistic[2L], 2), nsmall = 2),
      " (descriptive; positive favors the lag curve)\n", sep = "")
  cat("  Kernel curve outside the ", format(100 * x$level), "% band in ",
      round(100 * x$outside_band), "% of rings\n", sep = "")
  if (isTRUE(x$last_ring_excludes_zero))
    cat("  The band at the last ring excludes zero: weight may continue ",
        "past max_D.\n", sep = "")
  cat("  plot() shows the curves; ?kernel_shape_check explains what to fit ",
      "next.\n", sep = "")
  invisible(x)
}


#' Plot a Kernel Shape Check
#'
#' Draws the distributed lag curve from [kernel_shape_check()] with its
#' pointwise band, together with the ring weights the fitted kernel implies.
#'
#' @param x A `msr_kernel_shape_check` object from [kernel_shape_check()].
#' @param ... Not used.
#'
#' @return A `ggplot` object, returned invisibly. It is printed as a side
#'   effect, and it can be modified and printed again.
#'
#' @details
#' **How to read the plot.** The x-axis is distance from the point in map
#' units. The y-axis is each ring's share of the landscape effect per unit
#' distance, on the link scale and per unit of the raw raster value. The solid
#' black line and grey band are the distributed lag curve and its pointwise
#' band. The dashed red line is the curve the fitted kernel implies. A decaying
#' kernel's curve rises from zero, peaks, and falls, because rings farther out
#' hold more cells. Where the dashed line leaves the band, the data disagree
#' with the kernel's shape at that distance. A second hump or a sign change in
#' the black line suggests two scales for one layer, a single hump of a
#' different width suggests another kernel shape, and a band that excludes
#' zero at the last ring suggests weight beyond `max_D`. See
#' [kernel_shape_check()] for what to fit next.
#'
#' @seealso [kernel_shape_check()]
#'
#' @export
#' @method plot msr_kernel_shape_check
#' @importFrom ggplot2 ggplot aes geom_ribbon geom_hline geom_line
#'   scale_color_manual scale_linetype_manual scale_fill_manual labs theme
#' @importFrom cowplot theme_cowplot
plot.msr_kernel_shape_check <- function(x, ...) {
  if (!inherits(x, "msr_kernel_shape_check"))
    stop("`x` must be a `msr_kernel_shape_check` object.", call. = FALSE)
  cv <- x$curve
  lag_label <- "Distributed lag"
  kernel_label <- paste("Fitted", x$kernel, "kernel")
  band_label <- paste0(format(100 * x$level), "% pointwise band")
  lines <- data.frame(
    distance = rep(cv$distance, 2L),
    value = c(cv$ring_weight, cv$kernel_weight),
    series = factor(rep(c(lag_label, kernel_label), each = nrow(cv)),
                    levels = c(lag_label, kernel_label))
  )
  band <- data.frame(distance = cv$distance, lower = cv$lower,
                     upper = cv$upper, band = band_label)

  g <- ggplot() +
    geom_ribbon(data = band, aes(x = distance, ymin = lower, ymax = upper,
                                 fill = band)) +
    geom_hline(yintercept = 0, color = "grey50", linewidth = 0.4) +
    geom_line(data = lines, aes(x = distance, y = value, color = series,
                                linetype = series), linewidth = 0.9) +
    scale_fill_manual(values = stats::setNames("grey85", band_label),
                      name = NULL) +
    scale_color_manual(values = stats::setNames(c("black", "#C0392B"),
                                                c(lag_label, kernel_label)),
                       name = NULL) +
    scale_linetype_manual(values = stats::setNames(c("solid", "dashed"),
                                                   c(lag_label, kernel_label)),
                          name = NULL) +
    labs(x = "Distance (map units)", y = "Ring weight per unit distance",
         title = x$covariate) +
    theme_cowplot() +
    theme(legend.position = "bottom")
  print(g)
  invisible(g)
}

utils::globalVariables(c("distance", "lower", "upper", "value", "series", "band"))
