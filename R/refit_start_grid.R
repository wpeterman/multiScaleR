# Grid start and log-scale search for the default refit backend
# (start_strategy = "grid").
#
# The refit search used to start every fit at 0.275 * max_D and run L-BFGS-B
# on sigma / max_D. L-BFGS-B's first step is the raw negative gradient (it
# starts from an identity Hessian), and the negative log-likelihood's
# gradient is usually much larger than the search box, so the first trial
# point was a corner of the box in about 90% of simulated fits. The search
# then climbed whichever mode lay near that corner, and on multimodal
# surfaces it missed the best optimum by more than 0.5 log-likelihood units
# in about 5% of fits. The grid strategy starts from the best point of a
# coarse log-spaced grid and searches on log(sigma) with a limited first
# step. In the same simulation it missed in about 0.9% of fits, at a similar
# number of refits.

# Largest number of optimized scales for which the start is chosen from a
# full grid (5 values per scale, so at most 125 points). With more scales the
# start comes from 7-value scans of each sigma in turn (7 refits per scale).
.msr_grid_max_covs <- 3L

# First trial step of the log-scale search, in log units: each sigma moves by
# at most a factor of exp(0.3), about 1.35.
.msr_grid_step_log <- 0.3


#' Candidate starts for the grid strategy
#'
#' One row per grid point, holding the full internal parameter vector:
#' log-spaced sigma values between the search bounds (7 values for one
#' optimized scale, 5 per axis for two or three), followed by any shape
#' values, which stay at their starting values.
#'
#' @param lower,upper Internal search bounds for every parameter.
#' @param n_covs Number of optimized scales (the leading parameters).
#' @param par Starting parameter vector; supplies the shape values.
#' @return A numeric matrix with one row per candidate start.
#' @noRd
.msr_start_grid <- function(lower, upper, n_covs, par) {
  n_axis <- if (n_covs == 1L) 7L else 5L
  # The end values equal the bounds exactly (.msr_log_sequence()), so a grid
  # start in a corner counts as a start on a bound.
  axes <- lapply(seq_len(n_covs), function(j)
    .msr_log_sequence(lower[j], upper[j], n_axis))
  grid <- as.matrix(expand.grid(axes, KEEP.OUT.ATTRS = FALSE))
  extra <- par[-seq_len(n_covs)]
  if (length(extra))
    grid <- cbind(grid, matrix(extra, nrow(grid), length(extra), byrow = TRUE))
  unname(grid)
}


#' Bounded central-difference gradient
#'
#' The finite differences that `optim()` uses for L-BFGS-B: a step of `h`
#' each way, cut short at a bound.
#'
#' @param evaluate Function of a list of parameter vectors that returns their
#'   objective values (serially or on parallel workers).
#' @param x Point at which to differentiate.
#' @param lower,upper Bounds for `x`.
#' @param h Step size.
#' @return The gradient at `x`.
#' @noRd
.msr_fd_gradient <- function(evaluate, x, lower, upper, h = 1e-3) {
  p <- length(x)
  up <- lapply(seq_len(p), function(i) { y <- x; y[i] <- min(x[i] + h, upper[i]); y })
  dn <- lapply(seq_len(p), function(i) { y <- x; y[i] <- max(x[i] - h, lower[i]); y })
  v <- evaluate(c(up, dn))
  step <- vapply(seq_len(p), function(i) up[[i]][i] - dn[[i]][i], numeric(1))
  (v[seq_len(p)] - v[p + seq_len(p)]) / step
}


#' Hessian of the objective in internal units
#'
#' Equal to the Hessian `optim(hessian = TRUE)` returns at the same point:
#' `stats::optimHess()` differentiates an unbounded central-difference
#' gradient with steps of 0.001, the gradient `optim()` itself uses for its
#' Hessian. Supplying that gradient lets parallel workers evaluate it.
#'
#' @param evaluate As in `.msr_fd_gradient()`.
#' @param par Point at which to evaluate the Hessian.
#' @return A square matrix.
#' @noRd
.msr_refit_hessian <- function(evaluate, par) {
  h <- 1e-3
  gradient <- function(x) {
    p <- length(x)
    up <- lapply(seq_len(p), function(i) { y <- x; y[i] <- x[i] + h; y })
    dn <- lapply(seq_len(p), function(i) { y <- x; y[i] <- x[i] - h; y })
    v <- evaluate(c(up, dn))
    (v[seq_len(p)] - v[p + seq_len(p)]) / (2 * h)
  }
  stats::optimHess(par, fn = function(x) NA_real_, gr = gradient)
}


#' Choose the grid strategy's start
#'
#' Evaluates every candidate start and keeps the one with the lowest
#' objective. Failed refits (the `1e6^10` value) and errors never win. When
#' every candidate fails, the default start is kept.
#'
#' @param candidates Matrix from `.msr_start_grid()`.
#' @param evaluate As in `.msr_fd_gradient()`; must return `Inf` or the
#'   failure value for a failed refit rather than stop.
#' @param fallback,fallback_value The default start and its objective value.
#' @param unit_conv,covariates Used to report the grid in map units.
#' @return A list with the chosen `par` and its `value`, and `diagnostic`,
#'   the `start_grid` entry of `diagnostics()`.
#' @noRd
.msr_choose_grid_start <- function(candidates, evaluate, fallback, fallback_value,
                                   unit_conv, covariates, penalty = 1e6^10) {
  values <- as.numeric(evaluate(lapply(seq_len(nrow(candidates)),
                                       function(i) candidates[i, ])))
  values[!is.finite(values) | values >= penalty] <- Inf
  n_covs <- length(covariates)
  table <- as.data.frame(candidates[, seq_len(n_covs), drop = FALSE] * unit_conv)
  names(table) <- covariates
  table$log_likelihood <- -values
  if (any(is.finite(values))) {
    best <- which.min(values)
    par <- candidates[best, ]
    value <- values[best]
  } else {
    par <- fallback
    value <- fallback_value
  }
  list(par = par, value = value,
       diagnostic = list(code = "start_grid", triggered = FALSE, method = "grid",
                         points = nrow(candidates),
                         start = stats::setNames(par[seq_len(n_covs)] * unit_conv, covariates),
                         grid = table))
}


#' L-BFGS-B search on log(sigma) with a limited first step
#'
#' Runs the refit search on the logarithm of the leading `n_log` parameters
#' (the scales; shapes keep their own units). L-BFGS-B starts from an
#' identity Hessian, so its first trial point is `start - gradient` (cut at
#' the bounds). `fnscale` is set from the gradient at the start so that this
#' first step moves each parameter by at most `step_log` (log units for the
#' scales), and `factr` is lowered by the same factor so that the stopping
#' rule stays relative to the objective, as in a default `optim()` call.
#'
#' @param par Start, in internal units (sigma / max_D, then shapes).
#' @param value Objective value at `par`, or `NULL` to evaluate it.
#' @param evaluate As in `.msr_fd_gradient()`, in internal units.
#' @param search Function `(u0, fn, lower, upper, control)` that runs
#'   L-BFGS-B from `u0` on the log-scale objective `fn` (a parallel search
#'   evaluates `.msr_worker_objective_log()` on its workers instead) and
#'   returns an `optim()`-style list.
#' @param lower,upper Bounds in internal units.
#' @param n_log Number of leading parameters searched on the log scale.
#' @param maxit Iteration limit.
#' @param penalty The objective's failure value.
#' A stop with code 51 or 52 gets one restart from its solution; see the
#' comment in the body.
#' @return An `optim()`-style list in internal units, with `hessian` from
#'   `.msr_refit_hessian()` at the estimate.
#' @noRd
.msr_log_search <- function(par, value, evaluate, search, lower, upper, n_log,
                            maxit = 1000, step_log = .msr_grid_step_log,
                            penalty = 1e6^10) {
  idx <- seq_len(n_log)
  to_u <- function(x) { x[idx] <- log(x[idx]); x }
  to_par <- function(u) { u[idx] <- exp(u[idx]); u }
  u0 <- to_u(par); lu <- to_u(lower); uu <- to_u(upper)
  evaluate_u <- function(points) evaluate(lapply(points, to_par))
  fn_u <- function(u) evaluate(list(to_par(u)))

  if (is.null(value)) value <- evaluate(list(par))
  control <- list(maxit = maxit)
  if (is.finite(value) && value < penalty) {
    g0 <- .msr_fd_gradient(evaluate_u, u0, lu, uu)
    scale <- max(abs(g0)) / step_log
    if (is.finite(scale) && scale > 1) {
      control$fnscale <- scale
      control$factr <- 1e7 * min(1, max(abs(value), 1) / scale)
    }
  }
  res <- search(u0, fn_u, lu, uu, control)
  # L-BFGS-B can stop with a line-search error (code 51 or 52) at the optimum,
  # for example when the grid start lies almost on it or the refit objective
  # carries numerical noise there; whether it does differs between platforms.
  # Restart once from the solution, as multiScale_joint() does. A restart
  # that cannot lower the value confirms the point as converged. A search
  # that never left its start is not restarted: a restart from the same
  # point repeats the stop exactly, and the start-stall diagnostic must see
  # the original code (refits that fail next to the start cause this).
  if (isTRUE(res$convergence %in% c(51L, 52L)) &&
      !identical(as.numeric(res$par), as.numeric(u0))) {
    again <- tryCatch(search(res$par, fn_u, lu, uu, control),
                      error = function(e) NULL)
    if (!is.null(again) && is.finite(again$value) &&
        again$value <= res$value + 1e-6) {
      again$message <- paste0("restarted after line-search stop: ", res$message)
      if (again$convergence %in% c(51L, 52L) &&
          abs(again$value - res$value) < 1e-6)
        again$convergence <- 0L
      res <- again
    }
  }
  # A search that never moved returns its start exactly, which the
  # start-stall diagnostic compares with identical().
  res$par <- if (identical(as.numeric(res$par), as.numeric(u0))) par else to_par(res$par)
  res$hessian <- .msr_refit_hessian(evaluate, res$par)
  res
}
