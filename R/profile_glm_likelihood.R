# Fix selected log parameters and reoptimize the remainder. Retain independent
# starts so profiling does not silently inherit one nuisance-parameter basin.
.msr_profile_at <- function(object, index, value, reoptimize = TRUE) {
  pf <- object$profile_fit
  fit <- .msr_analytic_profile_fit(object, index, value, rbind(pf$par, pf$starts), reoptimize)
  if (is.null(fit)) stop("No nuisance fit passed the profile convergence checks.", call. = FALSE)
  fit$value
}

# Profiled fit at one value. A start that misses the convergence checks still
# bounds the profile from above, so its value counts when it is below
# `cutoff` (interval searches pass their likelihood cutoff). The default never
# uses such a start, as profile_sigma() slices need converged values. A fit
# better than the stored optimum stops, unless `on_better = "return"`, which
# returns it (profile_sigma() warns instead).
.msr_analytic_profile_fit <- function(object, index, value, starts, reoptimize = TRUE,
                                      cutoff = -Inf, on_better = c("stop", "return")) {
  on_better <- match.arg(on_better)
  pf <- object$profile_fit
  obj <- pf$contract$objective
  fixed <- pf$par
  fixed[index] <- value
  free <- if (reoptimize) setdiff(seq_along(fixed), index) else
    if (obj$family == "nbinom2") length(fixed) else integer()
  if (!length(free)) {
    nll <- tryCatch(obj$fn(fixed), error = function(e) NA_real_)
    if (!is.finite(nll)) return(NULL)
    if (reoptimize && on_better == "stop" && nll < object$optim_results$value - 1e-5)
      stop("Profiling found a better optimum; refit with additional starts before inference.", call. = FALSE)
    return(list(value = nll, par = fixed))
  }
  expand <- function(par) { z <- fixed; z[free] <- par; z }
  reduced <- list(fn = function(par) obj$fn(expand(par)),
                  gr = function(par) obj$gr(expand(par))[free])
  if (is.function(obj$reset_start)) reduced$reset_start <- obj$reset_start
  if (is.function(obj$cold_evaluate)) reduced$cold_evaluate <- function(par) {
    z <- obj$cold_evaluate(expand(par)); z$gradient <- z$gradient[free]; z
  }
  fits <- .msr_multistart(reduced, unique(starts[, free, drop = FALSE]), pf$lower[free], pf$upper[free],
    gradient_tolerance = pf$control$gradient_tolerance,
    control = list(iter.max = pf$control$iter.max, eval.max = pf$control$eval.max,
                   rel.tol = 1e-11, x.tol = 1e-9))
  best <- fits$best
  rec <- fits$records
  loose <- which(!rec$eligible & is.finite(rec$value) & rec$value < cutoff)
  if (length(loose)) {
    k <- loose[which.min(rec$value[loose])]
    if (is.null(best) || rec$value[k] < best$objective)
      best <- list(objective = rec$value[k], par = fits$fits[[k]]$par)
  }
  if (is.null(best)) return(NULL)
  if (on_better == "stop" && best$objective < object$optim_results$value - 1e-5)
    stop("Profiling found a better optimum; refit with additional starts before inference.", call. = FALSE)
  list(value = best$objective, par = expand(best$par))
}

.msr_profile_likelihood_intervals <- function(object, level = .95) {
  validate_scalar_numeric(level, "level", lower = 0, upper = 1,
                          inclusive_lower = FALSE, inclusive_upper = FALSE)
  # The analytic backends profile their stored objective. joint_mixed profiles
  # through native refits (see .msr_mixed_profiler()). Both supply log scales,
  # their bounds, and the profiled negative log-likelihood at one log scale.
  mixed <- identical(object$backend, "joint_mixed")
  pf <- if (mixed) .msr_mixed_profiler(object) else object$profile_fit
  p <- nrow(object$scale_est)
  target <- object$optim_results$value + stats::qchisq(level, 1) / 2
  limits <- matrix(NA_real_, p, 2L)
  bounded <- matrix(FALSE, p, 2L)
  for (j in seq_len(p)) {
    # Zero-effect check: when the model without this covariate fits within
    # the cutoff, every sigma in the search range is supported.
    if (!mixed) {
      zero <- .msr_analytic_zero_effect(object, j)
      if (!is.null(zero) && zero$value < object$optim_results$value - 1e-5)
        stop("Profiling found a better optimum; refit with additional starts before inference.",
             call. = FALSE)
      if (!is.null(zero) && zero$value < target) {
        limits[j, ] <- c(pf$lower[j], pf$upper[j])
        bounded[j, ] <- TRUE
        next
      }
    }
    # With several scales, each refit starts from the nearest solved point,
    # and a value at or above the cutoff is rechecked from the stored starts.
    at <- if (mixed) function(z, verify = TRUE) pf$at(j, z) else
      .msr_profile_points(function(z, starts)
        .msr_analytic_profile_fit(object, j, z, starts, cutoff = target),
        rbind(pf$par, pf$starts), target, nearby = p > 1L)
    for (side in 1:2) {
      bound <- if (side == 1L) pf$lower[j] else pf$upper[j]
      endpoint <- .msr_profile_limit(at, pf$par[j], bound, target, tol = 1e-5,
                                     warm_root = !mixed)
      limits[j, side] <- endpoint$endpoint
      bounded[j, side] <- endpoint$bound_limited
    }
  }
  limits <- exp(limits) * object$kernel_inputs$unit_conv
  rownames(limits) <- rownames(object$scale_est)
  colnames(limits) <- c("2.5%", "97.5%")
  dimnames(bounded) <- dimnames(limits)
  method <- ifelse(rowSums(bounded) > 0, "profile-bound-limited", "profile")
  method[rowSums(is.na(limits)) > 0L] <- "profile-unresolved"
  list(intervals = as.data.frame(limits),
       method = stats::setNames(method, rownames(limits)),
       bound_limited = bounded, level = level)
}
