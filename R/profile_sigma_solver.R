# Shared machinery for profile_sigma(method = "profile"), its adaptive
# refinement, profile_sigma_pair(), and the zero-effect check that
# summary(profile = TRUE) also uses.
#
# Values are negative log-likelihoods (NLL) throughout. A value is "inside"
# when it is below the cutoff, the fitted NLL plus qchisq(level, df) / 2. Any
# valid refit value bounds the profile from above, so a refit below the cutoff
# places sigma inside the region whatever its optimizer code. A value at or
# above the cutoff counts as outside only after a converged or confirmed refit
# from independent starts.


# ---- Backend solvers ---------------------------------------------------------

# Build the profile solver for a fit. Coordinates are the backend's optimizer
# coordinates for one scale: sigma / unit_conv on the refit backend, and
# log(sigma / unit_conv) on the analytic and joint_mixed backends.
#
# * fit(j, coord, starts): fix scale(s) `j` at `coord`, refit every other free
#   parameter from each row of `starts` (full parameter vectors), and return
#   NULL when no refit gives a valid likelihood, or list(value, par, usable).
#   `usable` is FALSE for a refit that stopped early at or above the cutoff,
#   whose value is then only an upper bound on the profile.
# * starts: independent starts, used to confirm values outside the cutoff.
# * warm: FALSE when fit() ignores `starts`. joint_mixed refits always run
#   from every eligible start of the fit, so each value is already confirmed.
# * zero(j, starts): the fit of the model without covariate j (NULL when it
#   is unavailable), see .msr_refit_zero_effect().
#
# Refit-backend profiles use L-BFGS-B with factr = 1e9 rather than optim()'s
# 1e7. In tests this cut refits by 17% to 40% and moved profile values by
# less than 1e-6 log-likelihood units. summary(profile = TRUE) keeps the
# default tolerance.
.msr_profile_solver <- function(x, cutoff, control = list(maxit = 250, factr = 1e9)) {
  p <- nrow(x$scale_est)
  unit_conv <- x$kernel_inputs$unit_conv
  log_coord <- function(sigma) log(sigma / unit_conv)
  log_sigma <- function(coord) exp(coord) * unit_conv

  if (.msr_analytic_backend(x)) {
    pf <- x$profile_fit
    return(list(
      coord = log_coord, sigma = log_sigma,
      value_hat = x$optim_results$value, par_hat = pf$par,
      starts = rbind(pf$par, pf$starts), warm = TRUE,
      sigmas = function(par) exp(par[seq_len(p)]) * unit_conv,
      slope = function(j, par) .msr_analytic_slope(x, j, par),
      fit = function(j, coord, starts) {
        fit <- tryCatch(.msr_analytic_profile_fit(x, j, coord, starts, cutoff = cutoff,
                                                  on_better = "return"),
                        error = function(e) NULL)
        if (is.null(fit)) return(NULL)
        list(value = fit$value, par = fit$par, usable = TRUE,
             slope = if (length(j) == 1L) .msr_analytic_slope(x, j, fit$par) else NA_real_)
      },
      zero = function(j, starts = NULL) .msr_analytic_zero_effect(x, j, starts)))
  }

  if (identical(x$backend, "joint_mixed")) {
    mp <- .msr_mixed_profiler(x)
    return(list(
      coord = log_coord, sigma = log_sigma,
      value_hat = x$optim_results$value, par_hat = mp$par,
      starts = NULL, warm = FALSE,
      sigmas = function(par) exp(par) * unit_conv,
      fit = function(j, coord, starts) {
        if (length(j) != 1L) return(NULL)
        r <- tryCatch(mp$at(j, coord, reoptimize = TRUE, check_optimum = FALSE,
                            details = TRUE),
                      error = function(e) NULL)
        if (is.null(r) || !is.finite(r$value)) NULL else
          list(value = r$value, par = r$par, usable = TRUE)
      },
      zero = function(j, starts = NULL) NULL))
  }

  # Default refit backend: natural-scale sigmas (then any expow shapes). One
  # exact cache serves every refit of the full model (a custom refit_fn might
  # not be deterministic, so it gets none).
  bounds <- parameter_bounds(x)
  par_hat <- x$optim_results$par
  cache <- if (is.null(x$opt_context$refit_fn)) new.env(parent = emptyenv())
  points <- list()
  point <- function(j) {
    key <- paste(j, collapse = ",")
    if (is.null(points[[key]]))
      points[[key]] <<- .msr_refit_profile_point(x, j, bounds$lower, bounds$upper, cutoff,
                                                 control = control, cache = cache)
    points[[key]]
  }
  list(
    coord = function(sigma) sigma / unit_conv, sigma = function(coord) coord * unit_conv,
    value_hat = x$optim_results$value, par_hat = par_hat,
    starts = .msr_refit_spread_starts(par_hat, p, bounds), warm = TRUE,
    sigmas = function(par) par[seq_len(p)] * unit_conv,
    fit = function(j, coord, starts) {
      fit <- point(j)(coord, starts)
      if (!.msr_refit_profile_value_ok(fit)) return(NULL)
      list(value = fit$value, par = fit$par_full, usable = .msr_refit_profile_ok(fit, cutoff))
    },
    zero = function(j, starts = NULL)
      .msr_refit_zero_effect(x, j, rbind(par_hat, starts), bounds$lower, bounds$upper,
                             control = control))
}

# Independent starts for refit profiles: the estimate, plus every sigma set
# to 15%, 50% and 85% of the log search range (shapes stay at the estimate).
# The profiled scale's own entry is replaced at each point.
.msr_refit_spread_starts <- function(par_hat, p, bounds) {
  if (p < 2L) return(rbind(par_hat))
  index <- seq_len(p)
  hi <- bounds$upper[index]
  lo <- pmax(bounds$lower[index], hi * 1e-4)
  spread <- lapply(c(.15, .5, .85), function(q) {
    s <- par_hat
    s[index] <- exp(log(lo) + q * (log(hi) - log(lo)))
    s
  })
  unique(do.call(rbind, c(list(par_hat), spread)))
}


# Slope of the log-likelihood with respect to log sigma of scale j at a
# solution `par`, from the analytic objective's gradient. With every other
# free parameter at its best value, this partial derivative is also the slope
# of the slice or profile itself. NA when the gradient cannot be evaluated.
.msr_analytic_slope <- function(x, j, par) {
  g <- tryCatch(x$profile_fit$contract$objective$gr(par), error = function(e) NULL)
  if (is.null(g) || length(g) < j || !is.finite(g[j])) NA_real_ else -g[j]
}


# ---- Profile curves ----------------------------------------------------------

# Evaluate one covariate at `sigma` (map units) as a slice or a profile, then
# optionally refine. `spec` holds coord() and sigma() converters, the
# estimate (`sigma_hat`, `value_hat`, `par_hat`), and either a `solver`
# (profile, with `zero`, the fit of the model without the covariate, or NULL)
# or `slice_nll(coord)` (slice). `side = "lower"` or `"upper"` keeps only the
# values on that side of the estimate (the estimate included), a warm chain
# that runs independently of the other side; .msr_profile_sides() runs both.
#
# Profile values come from a warm path that walks outward from the estimate,
# each refit starting at its neighbor's solution. Every value outside the
# cutoff, or worse than the model without the covariate, is then confirmed
# from independent starts and the neighbors' solutions. A confirmed
# improvement is carried to the neighbors with warm refits.
#
# With `refine = TRUE`, values are added at the geometric midpoint of each
# interval that crosses the cutoff, touches the lowest value, changes by more
# than 1 log-likelihood unit while touching the supported region, or sits
# next to a value more than 1 unit from the line through its neighbors, until
# intervals are narrower than `min_width` on log sigma or `max_added` values
# have been added.
.msr_profile_curve <- function(j, sigma, spec, cutoff, refine = FALSE,
                               max_added = 20L, min_width = 0.1,
                               side = c("both", "lower", "upper")) {
  side <- match.arg(side)
  solver <- spec$solver
  coord <- spec$coord
  tol <- 1e-6
  st <- new.env(parent = emptyenv())
  st$sigma <- numeric(); st$value <- numeric(); st$usable <- logical()
  st$verified <- logical(); st$par <- list(); st$slope <- numeric()
  zero <- spec$zero
  if (!is.null(zero) && !is.null(zero$par)) zero$par <- unname(zero$par)

  # Store a point (or update it) and keep the arrays sorted by sigma.
  insert <- function(s) {
    st$sigma <- c(st$sigma, s); st$value <- c(st$value, NA_real_)
    st$usable <- c(st$usable, FALSE); st$verified <- c(st$verified, FALSE)
    st$par <- c(st$par, list(NULL)); st$slope <- c(st$slope, NA_real_)
    o <- order(st$sigma)
    for (nm in c("sigma", "value", "usable", "verified", "par", "slope"))
      st[[nm]] <- st[[nm]][o]
    match(s, st$sigma)
  }
  # The usable fit wins; among equals, the lower value. TRUE when replaced.
  improve <- function(k, fit) {
    if (is.null(fit) || !is.finite(fit$value)) return(FALSE)
    old <- is.finite(st$value[k])
    take <- !old || (fit$usable && !st$usable[k]) ||
      (fit$usable == st$usable[k] && fit$value < st$value[k] - tol)
    if (take) {
      st$value[k] <- fit$value; st$usable[k] <- fit$usable; st$par[[k]] <- fit$par
      st$slope[k] <- if (is.null(fit$slope)) NA_real_ else fit$slope
    }
    take
  }
  # Solutions of the nearest solved points on either side of position k.
  neighbors <- function(k) {
    n <- length(st$sigma)
    left <- rev(seq_len(k - 1L)); right <- if (k < n) (k + 1L):n else integer()
    pick <- function(idx) { idx <- idx[!vapply(st$par[idx], is.null, logical(1))]
      if (length(idx)) st$par[[idx[1L]]] }
    do.call(rbind, list(pick(left), pick(right)))
  }
  solve_at <- function(k, starts) solver$fit(j, coord(st$sigma[k]), starts)
  e_index <- function() match(spec$sigma_hat, st$sigma)

  needs_check <- function(k) {
    if (st$verified[k]) return(FALSE)
    v <- st$value[k]
    !is.finite(v) || !st$usable[k] || v >= cutoff ||
      (!is.null(zero) && v > zero$value + tol)
  }
  # Carry an improvement outward in one direction while it keeps helping.
  carry <- function(k, step) {
    i <- k + step
    while (i >= 1L && i <= length(st$sigma) && i != e_index()) {
      if (!improve(i, solve_at(i, rbind(st$par[[i - step]])))) break
      i <- i + step
    }
  }
  confirm_all <- function() {
    if (!isTRUE(solver$warm)) return(invisible())
    repeat {
      todo <- which(vapply(seq_along(st$sigma), needs_check, logical(1)))
      if (!length(todo)) break
      k <- todo[1L]
      starts <- rbind(solver$starts, zero$par, neighbors(k))
      st$verified[k] <- TRUE
      if (improve(k, solve_at(k, starts))) {
        carry(k, -1L)
        carry(k, 1L)
      }
    }
  }
  evaluate_new <- function(k) {
    # Force the index first: a caller passing insert(s) would otherwise insert
    # only after st$sigma had been read, and the value would land one place off.
    force(k)
    if (is.null(solver)) {
      v <- spec$slice_nll(coord(st$sigma[k]))
      st$value[k] <- as.numeric(v)
      st$usable[k] <- is.finite(st$value[k])
      slope <- attr(v, "slope")
      st$slope[k] <- if (is.null(slope)) NA_real_ else slope
      return(invisible())
    }
    improve(k, solve_at(k, if (isTRUE(solver$warm)) neighbors(k)))
    if (!isTRUE(solver$warm)) st$verified[k] <- TRUE
  }

  # Base grid plus the estimate, on the requested side.
  base <- sort(unique(c(sigma, spec$sigma_hat)))
  base <- switch(side, both = base, lower = base[base <= spec$sigma_hat],
                 upper = base[base >= spec$sigma_hat])
  for (s in base) insert(s)
  e <- e_index()
  if (is.null(solver)) {
    for (k in seq_along(st$sigma)) evaluate_new(k)
  } else {
    st$value[e] <- spec$value_hat; st$usable[e] <- TRUE; st$verified[e] <- TRUE
    st$par[[e]] <- spec$par_hat
    if (is.function(solver$slope)) st$slope[e] <- solver$slope(j, spec$par_hat)
    n <- length(st$sigma)
    if (e < n) for (k in (e + 1L):n) evaluate_new(k)
    if (e > 1L) for (k in (e - 1L):1L) evaluate_new(k)
    confirm_all()
  }

  if (isTRUE(refine)) {
    added <- 0L
    repeat {
      ok <- which(is.finite(st$value))
      m <- length(ok)
      if (m < 2L || added >= max_added) break
      lx <- log(st$sigma[ok])
      v <- st$value[ok]
      inside <- v < cutoff
      # A limit lies inside the interval, or the curve changes by more than 1
      # log-likelihood unit across an interval that touches the region.
      flag <- inside[-1L] != inside[-m] |
        (abs(diff(v)) > 1 & (inside[-1L] | inside[-m]))
      top <- which.min(v)
      flag[c(top - 1L, top)[c(top > 1L, top < m)]] <- TRUE
      if (m >= 3L) for (i in 2:(m - 1L)) {
        chord <- v[i - 1L] + (v[i + 1L] - v[i - 1L]) *
          (lx[i] - lx[i - 1L]) / (lx[i + 1L] - lx[i - 1L])
        if (abs(v[i] - chord) > 1) flag[c(i - 1L, i)] <- TRUE
      }
      flag <- flag & diff(lx) > min_width
      if (!any(flag)) break
      mids <- exp((lx[-m] + lx[-1L])[flag] / 2)
      mids <- mids[seq_len(min(length(mids), max_added - added))]
      for (s in mids) {
        k <- insert(s)
        evaluate_new(k)
      }
      added <- added + length(mids)
      if (!is.null(solver)) confirm_all()
    }
  }

  value <- st$value
  value[!is.finite(value)] <- NA_real_
  slope <- st$slope
  slope[is.na(value)] <- NA_real_
  list(sigma = st$sigma, value = value, usable = st$usable, verified = st$verified,
       par = st$par, slope = slope, zero = zero)
}


# Join the lower and upper chains of one covariate; the estimate ends one
# chain and starts the other, so it is kept once.
.msr_profile_join <- function(lower, upper) {
  keep <- seq_along(upper$sigma)[-1L]
  list(sigma = c(lower$sigma, upper$sigma[keep]),
       value = c(lower$value, upper$value[keep]),
       usable = c(lower$usable, upper$usable[keep]),
       verified = c(lower$verified, upper$verified[keep]),
       par = c(lower$par, upper$par[keep]),
       slope = c(lower$slope, upper$slope[keep]),
       zero = lower$zero)
}


# ---- Zero-effect check ---------------------------------------------------------

# The model without covariate j nests in the full model at every sigma of j:
# with that covariate's terms at zero, its scale has no effect. So the
# likelihood of any fit of the reduced model bounds the profile of sigma_j
# from above across the whole search range. When that value lies below the
# cutoff, every sigma of j is supported, and no interval search is needed.

# TRUE when setting `covariate` to zero removes exactly the model terms that
# depend on it. Every formula variable that uses the covariate must evaluate
# to all zeros when it is zero, as linear terms, products, interactions and
# I(x^2) do. The check fails for offsets, random-effect terms, transforms such
# as exp() or poly(), a custom refit function, and any use outside a formula.
.msr_zero_effect_ok <- function(x, covariate) {
  ctx <- x$opt_context
  if (is.null(ctx) || !is.null(ctx$refit_fn) || is.null(ctx$fitted_mod)) return(FALSE)
  unmarked <- identical(ctx$mod_class, "unmarked")
  data <- if (unmarked) tryCatch(ctx$umf_template@siteCovs, error = function(e) NULL) else
    ctx$data_template
  if (!is.data.frame(data) || !nrow(data) || !covariate %in% names(data)) return(FALSE)
  model <- ctx$fitted_mod
  forms <- .msr_model_formulas(model, unmarked)
  if (!length(forms)) return(FALSE)

  # Arguments of the fitting call other than formulas and the data must not
  # name the covariate (for example `weights = cov` or `offset = cov`).
  cl <- tryCatch(stats::getCall(if (unmarked) model else .analysis_model(model)),
                 error = function(e) NULL)
  if (is.call(cl)) {
    args <- as.list(cl)[-1L]
    nms <- names(args)
    if (is.null(nms)) nms <- rep("", length(args))
    for (i in seq_along(args)) {
      a <- args[[i]]
      if (nms[i] == "data" || (is.call(a) && identical(a[[1L]], as.name("~")))) next
      if (covariate %in% all.vars(a)) return(FALSE)
    }
  }

  data[[covariate]] <- 0
  bad <- FALSE
  vars <- list()
  walk <- function(e) {
    if (is.symbol(e)) {
      if (identical(as.character(e), covariate)) vars[[length(vars) + 1L]] <<- e
      return(invisible())
    }
    if (!is.call(e)) return(invisible())
    head <- if (is.symbol(e[[1L]])) as.character(e[[1L]]) else ""
    if (head %in% c("~", "+", "-", "*", ":", "/", "%in%", "(")) {
      for (a in as.list(e)[-1L]) walk(a)
    } else if (head == "^") {
      walk(e[[2L]])
    } else if (covariate %in% all.vars(e)) {
      if (head %in% c("|", "||", "offset")) bad <<- TRUE else vars[[length(vars) + 1L]] <<- e
    }
    invisible()
  }
  for (f in forms) walk(f)
  if (bad || !length(vars)) return(FALSE)
  for (i in seq_along(vars)) {
    env <- environment(forms[[1L]])
    if (is.null(env)) env <- baseenv()
    value <- tryCatch(eval(vars[[i]], data, env), error = function(e) NULL)
    if (!is.numeric(value) || NROW(value) != nrow(data) || any(!is.finite(value)) ||
        any(value != 0)) return(FALSE)
  }
  TRUE
}

# Every formula a model uses: the main formula, plus glmmTMB zero-inflation
# and dispersion formulas, or every formula slot of an unmarked fit.
.msr_model_formulas <- function(model, unmarked = FALSE) {
  is_formula <- function(f) inherits(f, "formula")
  if (unmarked) {
    out <- list()
    for (s in methods::slotNames(model)) {
      v <- tryCatch(methods::slot(model, s), error = function(e) NULL)
      if (is_formula(v)) out[[length(out) + 1L]] <- v
      if (is.list(v) && length(v) && all(vapply(v, is_formula, logical(1))))
        out <- c(out, unname(v))
    }
    return(out)
  }
  analysis <- .analysis_model(model)
  main <- tryCatch(stats::formula(analysis), error = function(e) NULL)
  out <- if (is_formula(main)) list(main) else list()
  extra <- tryCatch(analysis$modelInfo$allForm, error = function(e) NULL)
  if (is.list(extra)) out <- c(out, Filter(is_formula, unname(extra)))
  out
}

# Refit backend: fit the model with covariate j set to zero (see the
# kernel_scale_fn() hook), with the other scales refit from each start and
# sigma_j (and its shape) held fixed, since they no longer matter. Scales in
# `hold` (hard radii in profile_predict()) also stay at their estimates.
# Returns NULL when the reduction is not valid for the model or every refit
# fails; otherwise list(value, par) for the lowest valid value.
.msr_refit_zero_effect <- function(x, j, starts, lower, upper,
                                   control = list(maxit = 250), hold = integer()) {
  covs <- rownames(x$scale_est)
  if (!.msr_zero_effect_ok(x, covs[j])) return(NULL)
  reduced <- x
  reduced$opt_context$zero_covariates <- covs[j]
  p <- length(covs)
  fixed <- unique(c(j, if (identical(x$kernel_inputs$kernel, "expow")) p + j, hold))
  par_hat <- x$optim_results$par
  best <- NULL
  starts <- unique(rbind(starts))
  for (i in seq_len(nrow(starts))) {
    fit <- profile_eval(reduced, fixed, par_hat[fixed], starts[i, ], lower, upper, control)
    if (.msr_refit_profile_value_ok(fit) && (is.null(best) || fit$value < best$value))
      best <- list(value = fit$value, par = fit$par_full)
    if (length(fixed) == length(par_hat)) break
  }
  best
}

# Analytic backends: the same reduced model, built by dropping every design
# column that depends on kernel j (products and factor interactions
# included). The other scales and any NB2 dispersion are refit from the
# stored starts. Every finite evaluation is a valid likelihood of the reduced
# model, so the lowest final value of any start is kept, converged or not.
.msr_analytic_zero_effect <- function(x, j, starts = NULL) {
  pf <- x$profile_fit
  obj <- pf$contract$objective
  design <- .msr_drop_kernel_design(obj, j)
  if (is.null(design)) return(NULL)
  factory <- if (isTRUE(obj$boundary_nb2)) .msr_joint_nb2_objective else
    .msr_profile_glm_objective
  reduced <- tryCatch(factory(obj$engine, obj$y, obj$family, obj$X_fixed, obj$offset,
                              obj$weights, obj$trials, response_design = design),
                      error = function(e) NULL)
  if (is.null(reduced)) return(NULL)
  p <- obj$engine$p
  fixed <- c(j, if (identical(obj$engine$kernel, "expow")) p + j)
  base <- pf$par
  free <- setdiff(seq_along(base), fixed)
  if (!length(free)) {
    value <- tryCatch(reduced$fn(base), error = function(e) NA_real_)
    return(if (is.finite(value)) list(value = value, par = base))
  }
  expand <- function(z) { out <- base; out[free] <- z; out }
  objective <- list(fn = function(z) reduced$fn(expand(z)),
                    gr = function(z) reduced$gr(expand(z))[free])
  S <- rbind(pf$par, pf$starts, starts)[, free, drop = FALSE]
  S <- unique(S[apply(S, 1L, function(s) all(s >= pf$lower[free] & s <= pf$upper[free])), ,
                drop = FALSE])
  if (!nrow(S)) return(NULL)
  fits <- tryCatch(.msr_multistart(objective, S, pf$lower[free], pf$upper[free],
    gradient_tolerance = pf$control$gradient_tolerance,
    control = list(iter.max = pf$control$iter.max, eval.max = pf$control$eval.max,
                   rel.tol = 1e-11, x.tol = 1e-9)),
    error = function(e) NULL)
  if (is.null(fits)) return(NULL)
  values <- vapply(seq_along(fits$fits), function(i) {
    v <- fits$records$value[i]
    if (is.finite(v) && !is.null(fits$fits[[i]]$par)) v else NA_real_
  }, numeric(1))
  if (!any(is.finite(values))) return(NULL)
  k <- which.min(values)
  list(value = values[k], par = expand(fits$fits[[k]]$par))
}

# Response design of the model without kernel j: the fixed columns and every
# column that does not depend on j. NULL for transformed-expression designs,
# whose columns cannot be dropped one kernel at a time.
.msr_drop_kernel_design <- function(obj, j) {
  design <- obj$response_design
  q <- obj$engine$p
  covariates <- obj$engine$covariates
  if (is.null(design)) {
    X <- obj$X_fixed
    keep <- setdiff(seq_len(q), j)
    multipliers <- cbind(X, matrix(1, nrow(X), length(keep),
                                   dimnames = list(NULL, covariates[keep])))
    dependence <- c(rep(list(integer()), ncol(X)), as.list(keep))
  } else {
    if (!is.null(design$expression_programs)) return(NULL)
    covariates <- design$covariates
    columns <- which(!vapply(design$dependence, function(d) j %in% d, logical(1)))
    multipliers <- design$multipliers[, columns, drop = FALSE]
    dependence <- design$dependence[columns]
  }
  if (!ncol(multipliers)) return(NULL)
  keys <- vapply(dependence, paste, character(1), collapse = ",")
  groups <- lapply(unique(keys), function(key) {
    selected <- which(keys == key)
    list(columns = selected, kernels = dependence[[selected[1L]]])
  })
  structure(list(multipliers = multipliers, dependence = dependence, groups = groups,
                 covariates = covariates, columns = colnames(multipliers),
                 n = nrow(multipliers), p = ncol(multipliers), q = q),
            class = "msr_response_design")
}
