#' Profile Two Scales of Effect Together
#'
#' Evaluates the log-likelihood on a grid of sigma values for two covariates
#' at once. The result maps which combinations of the two scales the data
#' support, and it shows when two correlated layers can trade roles, which a
#' profile of one scale at a time cannot show. Plot the result with
#' [plot.sigma_profile_pair()]. This function is experimental, and its
#' arguments and output may change.
#'
#' @param x A fitted `multiScaleR` object from [multiScale_optim()] with the
#'   default `"refit"` backend or the `"profile_glm"` or `"joint_nb2"`
#'   backend, and at least two optimized scales.
#' @param pair Character vector of two covariate names (rows of
#'   `x$scale_est`). Default: `NULL`, the first two covariates.
#' @param n_pts Positive integer, at least 3. Number of sigma values along each
#'   axis. The estimate of each scale is added to its axis, so the grid has
#'   `(n_pts + 1)^2` cells. Default: `12`.
#' @param method Character. `"profile"` (default) refits every other scale of
#'   effect at each cell, so the surface is a profile likelihood of the pair.
#'   `"slice"` holds every other scale (and any shape) at its estimate. With
#'   exactly two scales and a Gaussian or negative exponential kernel, the two
#'   methods give the same surface, the full likelihood of both scales.
#' @param spacing Character. `"log"` (default) or `"linear"` spacing of each
#'   axis.
#' @param sigma_range Optional positive numeric vector of length 2 giving the
#'   smallest and largest sigma, in map units, of both axes. Default: the
#'   search range of the fit, `min_D` to `max_D`. The analytic backends need
#'   values inside that range.
#' @param level Confidence level of the joint region. Default: `0.95`.
#' @param verbose Logical. Print progress messages. Default: `TRUE`.
#'
#' @return A list of class `sigma_profile_pair` with these elements:
#' * `surface`: data frame with one row per grid cell. The first two columns,
#'   named for the two covariates, give each scale's sigma in map units. `LL`
#'   is the log-likelihood (with the other scales refit for
#'   `method = "profile"`), `status` is `"profile"`, `"unconverged"` (a refit
#'   that stopped early, whose `LL` is only a lower bound), or `"failed"`
#'   (`LL` is `NA`), and `supported` is `TRUE` inside the joint region.
#' * `ridge`: a list with one data frame per covariate. For each sigma of that
#'   covariate on the grid, it gives the sigma of the other covariate with the
#'   highest log-likelihood (`best`) and that log-likelihood (`LL`), so it
#'   traces a profile of each scale read from the grid.
#' * `pair`, `opt_sigma` (the two estimates, in map units), `method`,
#'   `spacing`, `level`.
#' * `cutoff`: the log-likelihood that bounds the joint region, the fitted
#'   maximum minus `qchisq(level, 2) / 2` (3.00 units for 95%).
#' * `better_optimum`: `TRUE` when a cell beat the fitted log-likelihood by
#'   more than 0.001 units, meaning the fit missed its optimum. A warning
#'   says so.
#'
#' @details
#' # How the surface is computed
#'
#' Each cell fixes both scales and refits the model. With
#' `method = "profile"`, the other scales and shapes are refit as well. The
#' first cell is the estimate, and cells are solved outward from it, each
#' starting from its solved neighbor. A cell that lies outside the joint
#' region by less than 2 log-likelihood units is then rechecked from
#' independent starts, so the boundary of the region does not depend on one
#' starting path, and an improvement found there is carried to its neighbors.
#' With exactly two scales there is nothing else to refit, so each cell is a
#' single refit.
#'
#' The joint region uses a chi-square cutoff with 2 degrees of freedom,
#' because it covers two scales at once. It is wider along each axis than the
#' interval for one scale from `summary(fit, profile = TRUE)`, which uses 1
#' degree of freedom (1.92 units for 95%).
#'
#' **How to read the surface.** A compact, round region means the data
#' locate both scales and that the two estimates are nearly independent. A
#' long diagonal region means the two scales trade off: a larger scale for one
#' covariate can be offset by a smaller scale for the other. A cross-shaped or
#' L-shaped region, or two separate regions, means either layer can carry the
#' broad-scale effect while the other layer's scale is nearly free. Then
#' report the alternatives rather than a single pair of estimates.
#'
#' # Cost
#'
#' The default 12 values per axis give 169 cells. With two scales, that is
#' 169 refits, a few seconds for a generalized linear model. With more scales
#' and `method = "profile"`, each cell refits the other scales, which can
#' take 20 to 60 refits per cell. Use a coarser grid, or `method = "slice"`,
#' for slow models such as `unmarked` fits.
#'
#' Hard-radius covariates (landscape metrics, unweighted surface metrics, and
#' `kernel = "fixed"`) and the `"conditional_logit"` and `"joint_mixed"`
#' backends are not supported.
#'
#' @seealso [plot.sigma_profile_pair()], [profile_sigma()],
#'   [summary.multiScaleR()].
#'
#' @examples
#' \donttest{
#' data("landscape_counts")
#' data("surv_pts")
#' pts <- terra::vect(surv_pts)
#' land_rast <- terra::rast(system.file("extdata", "landscape.tif",
#'                                     package = "multiScaleR"))
#' kernel_inputs <- kernel_prep(pts = pts, raster_stack = land_rast,
#'                              max_D = 1700, kernel = "gaussian",
#'                              verbose = FALSE)
#' df <- data.frame(landscape_counts, kernel_inputs$kernel_dat)
#' mod <- glm(counts ~ site + land1 + land2, family = poisson(), data = df)
#' opt <- multiScale_optim(mod, kernel_inputs, n_cores = 1, verbose = FALSE)
#'
#' # 8 values per axis plus the estimates: 81 refits
#' pp <- profile_sigma_pair(opt, n_pts = 8, verbose = FALSE)
#' head(pp$surface)   # sigma of each layer (m), log-likelihood, support
#' plot(pp)           # supported region of (land1, land2) and the ridges
#' }
#'
#' @export
profile_sigma_pair <- function(x,
                               pair = NULL,
                               n_pts = 12,
                               method = c("profile", "slice"),
                               spacing = c("log", "linear"),
                               sigma_range = NULL,
                               level = 0.95,
                               verbose = TRUE) {
  .msr_stop_bayes_fit(x, "profile_sigma_pair")
  if (!inherits(x, "multiScaleR"))
    stop("`x` must be a fitted `multiScaleR` object.", call. = FALSE)
  method <- match.arg(method)
  spacing <- match.arg(spacing)
  validate_scalar_logical(verbose, "verbose")
  validate_scalar_numeric(n_pts, "n_pts", integerish = TRUE, positive = TRUE)
  if (n_pts < 3) stop("`n_pts` must be >= 3.", call. = FALSE)
  validate_scalar_numeric(level, "level", lower = 0, upper = 1,
                          inclusive_lower = FALSE, inclusive_upper = FALSE)

  covs <- rownames(x$scale_est)
  p <- length(covs)
  if (p < 2L)
    stop("`x` has one optimized scale; use profile_sigma() instead.", call. = FALSE)
  if (is.null(pair)) pair <- covs[1:2]
  if (!is.character(pair) || length(pair) != 2L || anyDuplicated(pair) ||
      !all(pair %in% covs))
    stop("`pair` must name two different covariates of `x`: ",
         paste0("`", covs, "`", collapse = ", "), ".", call. = FALSE)
  if (identical(x$backend, "conditional_logit") || identical(x$backend, "joint_mixed"))
    stop("profile_sigma_pair() does not support the ", x$backend, " backend.", call. = FALSE)
  hard <- .msr_hard_radius_covariates(x$kernel_inputs$scale_vars, x$kernel_inputs$kernel, covs)
  if (length(hard))
    stop("profile_sigma_pair() needs smooth kernels, but ",
         paste0("`", hard, "`", collapse = ", "),
         if (length(hard) == 1L) " has" else " have",
         " a hard radius, so the likelihood changes in steps.", call. = FALSE)
  value_hat <- x$optim_results$value
  if (!is.numeric(value_hat) || length(value_hat) != 1L || !is.finite(value_hat))
    stop("`x` lacks the fitted log-likelihood needed to profile.", call. = FALSE)

  min_D <- x$min_D
  max_D <- x$max_D
  if (is.null(sigma_range)) {
    sigma_range <- c(max(min_D, 1e-3), max_D)
  } else {
    validate_numeric_vector(sigma_range, "sigma_range", length_ = 2, positive = TRUE)
    sigma_range <- sort(sigma_range)
  }
  if (sigma_range[1] >= sigma_range[2])
    stop("`sigma_range` must contain two distinct values.", call. = FALSE)
  grid <- if (spacing == "log") exp(seq(log(sigma_range[1]), log(sigma_range[2]),
                                        length.out = n_pts)) else
    seq(sigma_range[1], sigma_range[2], length.out = n_pts)
  grid[c(1L, n_pts)] <- sigma_range
  if (.msr_analytic_backend(x) && any(grid < min_D | grid > max_D))
    stop(sprintf(paste0("%s profiles need sigma values within the fitted bounds, ",
                        "%s to %s map units."), x$backend, format(min_D), format(max_D)),
         call. = FALSE)

  cutoff <- value_hat + stats::qchisq(level, df = 2) / 2
  solver <- .msr_profile_solver(x, cutoff)
  ia <- match(pair[1], covs)
  ib <- match(pair[2], covs)
  # The slice fixes every kernel parameter at the estimate except the pair;
  # an NB2 dispersion on the analytic backends is still refit, as in
  # profile_sigma().
  n_kernel <- if (.msr_analytic_backend(x))
    length(x$profile_fit$contract$objective$engine$parameter_names) else length(solver$par_hat)
  fixed <- if (method == "profile") c(ia, ib) else seq_len(n_kernel)
  hat_a <- solver$sigma(solver$par_hat[ia])
  hat_b <- solver$sigma(solver$par_hat[ib])
  sa <- sort(unique(c(grid, hat_a)))
  sb <- sort(unique(c(grid, hat_b)))
  na <- length(sa)
  nb <- length(sb)
  ea <- match(hat_a, sa)
  eb <- match(hat_b, sb)

  value <- matrix(NA_real_, na, nb)
  usable <- matrix(FALSE, na, nb)
  checked <- matrix(FALSE, na, nb)
  pars <- vector("list", na * nb)
  idx <- function(a, b) (b - 1L) * na + a
  solve_cell <- function(a, b, starts) {
    coord <- if (method == "profile") solver$coord(c(sa[a], sb[b])) else {
      full <- solver$par_hat[fixed]
      full[c(ia, ib)] <- solver$coord(c(sa[a], sb[b]))
      full
    }
    solver$fit(fixed, coord, starts)
  }
  # The usable fit wins; among equals, the lower value.
  improve <- function(a, b, fit) {
    if (is.null(fit) || !is.finite(fit$value)) return(FALSE)
    old <- is.finite(value[a, b])
    take <- !old || (fit$usable && !usable[a, b]) ||
      (fit$usable == usable[a, b] && fit$value < value[a, b] - 1e-6)
    if (take) {
      value[a, b] <<- fit$value
      usable[a, b] <<- fit$usable
      pars[[idx(a, b)]] <<- fit$par
    }
    take
  }

  # Solve outward from the estimate: first along the estimate's row and
  # column, then every other cell from its neighbor nearer the estimate.
  value[ea, eb] <- value_hat
  usable[ea, eb] <- TRUE
  checked[ea, eb] <- TRUE
  pars[[idx(ea, eb)]] <- solver$par_hat
  if (verbose) cat(sprintf("Profiling `%s` and `%s` on a %d x %d grid...\n",
                           pair[1], pair[2], na, nb))
  order_from <- function(n, e) c(e, if (e < n) (e + 1L):n, if (e > 1L) (e - 1L):1L)
  rows <- order_from(na, ea)
  cols <- order_from(nb, eb)
  for (a in rows) for (b in cols) {
    if (a == ea && b == eb) next
    from_a <- if (a == ea) a else a - sign(a - ea)
    from_b <- if (a == ea) b - sign(b - eb) else b
    improve(a, b, solve_cell(a, b, rbind(pars[[idx(from_a, from_b)]])))
  }

  # Recheck cells just outside the region from independent starts and every
  # solved neighbor, then carry improvements to neighboring cells.
  margin <- 2
  near_edge <- function(a, b) !checked[a, b] && is.finite(value[a, b]) &&
    (value[a, b] >= cutoff || !usable[a, b]) && value[a, b] < cutoff + margin
  neighbors <- function(a, b) {
    nb_idx <- rbind(c(a - 1L, b), c(a + 1L, b), c(a, b - 1L), c(a, b + 1L))
    keep <- nb_idx[, 1] >= 1L & nb_idx[, 1] <= na & nb_idx[, 2] >= 1L & nb_idx[, 2] <= nb
    nb_idx[keep, , drop = FALSE]
  }
  if (isTRUE(solver$warm) && method == "profile" && length(setdiff(seq_len(p), c(ia, ib)))) {
    repeat {
      todo <- which(outer(seq_len(na), seq_len(nb), Vectorize(near_edge)), arr.ind = TRUE)
      if (!nrow(todo)) break
      a <- todo[1, 1]; b <- todo[1, 2]
      nbr <- neighbors(a, b)
      starts <- do.call(rbind, c(list(solver$starts),
        lapply(seq_len(nrow(nbr)), function(i) pars[[idx(nbr[i, 1], nbr[i, 2])]])))
      checked[a, b] <- TRUE
      if (improve(a, b, solve_cell(a, b, starts))) {
        queue <- list(c(a, b))
        while (length(queue)) {
          cell <- queue[[1L]]; queue <- queue[-1L]
          nbr <- neighbors(cell[1], cell[2])
          for (i in seq_len(nrow(nbr))) {
            u <- nbr[i, 1]; w <- nbr[i, 2]
            if (u == ea && w == eb) next
            if (improve(u, w, solve_cell(u, w, rbind(pars[[idx(cell[1], cell[2])]]))))
              queue[[length(queue) + 1L]] <- c(u, w)
          }
        }
      }
    }
  }

  value[!is.finite(value)] <- NA_real_
  if (all(is.na(value))) stop("Every refit of the pair failed.", call. = FALSE)
  ll <- -value
  surface <- data.frame(rep(sa, times = nb), rep(sb, each = na), as.vector(ll),
                        stringsAsFactors = FALSE)
  names(surface) <- c(pair, "LL")
  surface$status <- ifelse(is.na(as.vector(value)), "failed",
                           ifelse(as.vector(usable), "profile", "unconverged"))
  surface$supported <- as.vector(value) < cutoff

  ridge_of <- function(along) {
    if (along == 1L) {
      best <- apply(ll, 1L, function(r) if (all(is.na(r))) NA_integer_ else which.max(r))
      data.frame(sigma = sa, best = sb[best],
                 LL = vapply(seq_len(na), function(a) if (is.na(best[a])) NA_real_ else
                   ll[a, best[a]], numeric(1)))
    } else {
      best <- apply(ll, 2L, function(r) if (all(is.na(r))) NA_integer_ else which.max(r))
      data.frame(sigma = sb, best = sa[best],
                 LL = vapply(seq_len(nb), function(b) if (is.na(best[b])) NA_real_ else
                   ll[best[b], b], numeric(1)))
    }
  }
  ridge <- stats::setNames(list(ridge_of(1L), ridge_of(2L)), pair)

  better <- any(value < value_hat - 1e-3, na.rm = TRUE)
  if (better)
    warning(sprintf(paste0(
      "profile_sigma_pair() found a log-likelihood %s units higher than the fitted ",
      "model, so the fit missed its optimum. Refit with more starting values before ",
      "you rely on its estimates or intervals."),
      format(signif(value_hat - min(value, na.rm = TRUE), 3))), call. = FALSE)
  if (verbose) cat("Done.\n")

  structure(list(surface = surface, ridge = ridge, pair = pair,
                 opt_sigma = stats::setNames(c(hat_a, hat_b), pair),
                 method = method, spacing = spacing, level = level,
                 cutoff = -cutoff, better_optimum = better),
            class = "sigma_profile_pair")
}


#' Plot a Two-Scale Profile
#'
#' Draws the log-likelihood surface from [profile_sigma_pair()] as shaded
#' cells, with the joint region, both ridges, and the estimate.
#'
#' @param x A `sigma_profile_pair` object from [profile_sigma_pair()].
#' @param ... Not used.
#'
#' @return A `ggplot` object, returned invisibly. It is printed as a side
#'   effect, and it can be modified and printed again.
#'
#' @details
#' **How to read the plot.** Each axis is the sigma of one covariate in map
#' units, on a log scale when the grid is log-spaced. Cell shading shows how
#' far each cell's log-likelihood falls below the fitted maximum. The darkest
#' band is the joint region (within `qchisq(level, 2) / 2` units, 3.00 for a
#' 95% region). The solid line traces, for each sigma on the horizontal axis,
#' the vertical sigma with the highest log-likelihood, and the dashed line
#' does the same the other way. Where the two lines run together, the scales
#' are well identified; where they separate or jump, the scales trade off. The
#' red point marks the estimate. See [profile_sigma_pair()] for shapes to
#' look for.
#'
#' @seealso [profile_sigma_pair()]
#'
#' @export
#' @method plot sigma_profile_pair
#' @importFrom ggplot2 ggplot aes geom_rect geom_path geom_point scale_fill_manual
#'   scale_x_log10 scale_y_log10 labs
#' @importFrom cowplot theme_cowplot
plot.sigma_profile_pair <- function(x, ...) {
  if (!inherits(x, "sigma_profile_pair"))
    stop("`x` must be a `sigma_profile_pair` object.", call. = FALSE)
  s <- x$surface
  pair <- x$pair
  log_axes <- identical(x$spacing, "log")
  # Cell edges halfway between grid values (on the log scale for log grids).
  edges <- function(v) {
    u <- sort(unique(v))
    t <- if (log_axes) log(u) else u
    mid <- (t[-1L] + t[-length(t)]) / 2
    lo <- c(t[1L] - (mid[1L] - t[1L]), mid)
    hi <- c(mid, t[length(t)] + (t[length(t)] - mid[length(mid)]))
    if (log_axes) { lo <- exp(lo); hi <- exp(hi) }
    list(value = u, lo = lo, hi = hi)
  }
  ea <- edges(s[[pair[1]]])
  eb <- edges(s[[pair[2]]])
  ia <- match(s[[pair[1]]], ea$value)
  ib <- match(s[[pair[2]]], eb$value)
  cut <- stats::qchisq(x$level, 2) / 2
  drop <- max(s$LL, na.rm = TRUE) - s$LL
  band <- cut(drop, breaks = c(-Inf, cut, 2 * cut, 4 * cut, Inf), right = FALSE,
              labels = c(sprintf("within %.2f (joint region)", cut),
                         sprintf("%.2f to %.2f", cut, 2 * cut),
                         sprintf("%.2f to %.2f", 2 * cut, 4 * cut),
                         sprintf("more than %.2f", 4 * cut)))
  cells <- data.frame(xmin = ea$lo[ia], xmax = ea$hi[ia], ymin = eb$lo[ib],
                      ymax = eb$hi[ib], band = band)
  cells <- cells[!is.na(cells$band), , drop = FALSE]
  ra <- x$ridge[[pair[1]]]
  rb <- x$ridge[[pair[2]]]
  ra <- ra[stats::complete.cases(ra), , drop = FALSE]
  rb <- rb[stats::complete.cases(rb), , drop = FALSE]
  fills <- c("#08306B", "#4292C6", "#9ECAE1", "#F0F0F0")
  names(fills) <- levels(band)
  est <- data.frame(a = x$opt_sigma[[pair[1]]], b = x$opt_sigma[[pair[2]]])

  g <- ggplot() +
    geom_rect(data = cells, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                                fill = band)) +
    geom_path(data = ra, aes(x = sigma, y = best), linewidth = 0.8, color = "grey15") +
    geom_path(data = rb, aes(x = best, y = sigma), linewidth = 0.8, color = "grey15",
              linetype = "dashed") +
    geom_point(data = est, aes(x = a, y = b), color = "red", size = 3) +
    scale_fill_manual(values = fills, drop = FALSE,
                      name = "Log-likelihood below\nthe maximum") +
    labs(x = bquote(sigma ~ .(pair[1])), y = bquote(sigma ~ .(pair[2]))) +
    theme_cowplot()
  if (log_axes) g <- g + scale_x_log10() + scale_y_log10()
  print(g)
  invisible(g)
}

utils::globalVariables(c("xmin", "xmax", "ymin", "ymax", "band", "best", "a", "b"))
