#' Expected Information About a Kernel Scale
#'
#' Measure how much a set of sites is expected to tell you about a kernel
#' scale after allowing the habitat coefficient and other response terms to
#' change. Use the same calculation to rank sites for a survey or allocate
#' additional sites within a sampling budget.
#'
#' **Experimental.** `scale_information()` is new. Its arguments and output may
#' change in a minor release while the planning method is assessed.
#'
#' @param kernel_inputs A `multiScaleR_data` object made by [kernel_prep()]
#'   or [kernel_prep_by_group()]. Prepare the selected and candidate sites
#'   together with `bin = TRUE`. The covariate must be a kernel mean prepared
#'   with the Gaussian or negative exponential kernel.
#' @param covariate Name of one kernel covariate in `kernel_inputs`.
#' @param sigma Distinct positive reference scales in map units, between the
#'   input's `min_D` and `max_D`. Each value defines a separate calculation.
#'   The allocation averages gains across these values on the information
#'   scale, so the value with the most information usually dominates. See
#'   **Rank or allocate sites** in Details to weight them equally.
#' @param nuisance Numeric matrix of other response-model columns, with one
#'   row per prepared site. The default supplies an intercept. Supply all other
#'   columns, including the intercept if desired, when you pass a matrix.
#'   The function adds the focal kernel mean to these columns.
#' @param weights Nonnegative working information weights. Supply a scalar
#'   for all sites, a vector of length equal to the number of sites, or a
#'   matrix with one column per `sigma` in the supplied order. The default
#'   assigns unit weight to each site. A zero weight gives that site zero
#'   information.
#' @param slope A finite working habitat coefficient on the response model's
#'   linear predictor scale, per unit of the raw kernel mean. Supply a scalar
#'   or one value per `sigma`. Use the default of one to measure information
#'   for a unit habitat effect.
#' @param selected Integer positions or character point IDs of the initial
#'   sites. The default uses all prepared sites. When planning additions,
#'   supply an initial set that supports the focal habitat coefficient and
#'   every nuisance column at each reference scale.
#' @param add Nonnegative integer number of sites to add. The default ranks
#'   remaining sites without adding any. Pass a named vector of counts to
#'   specify the number of additions within particular strata.
#' @param strata Optional character vector or factor giving the stratum of
#'   each site. Required for named `add` counts.
#'
#' @return A list with the following elements.
#' * `information` is a data frame with one row per reference `sigma` and
#'   the total information before and after additions in `initial` and
#'   `final`. The columns `initial_rank` and `final_rank` give the rank of
#'   each weighted response design, with `n_terms` giving its column count.
#' * `site_information` is a site-by-sigma matrix giving each selected
#'   site's contribution to final information on log sigma. Its columns sum
#'   to `information$final` when missing entries are skipped. Unselected
#'   entries are `NA`.
#' * `candidate_gain` is a site-by-sigma matrix giving the expected increase
#'   in log-sigma information from adding each site to the final set.
#'   Selected entries are `NA`. A rank-deficient response design also gives
#'   `NA` gains because its current coefficients are aliased. Both matrices
#'   use point IDs as row names and reference sigma values as column names.
#' * `selected` gives the integer positions in `kernel_inputs` after
#'   allocation. `added` is a data frame with the selected `row`,
#'   `point_id`, `stratum`, and `gain` for each addition in order. The gain
#'   averages across reference scales and is calculated at the step when
#'   the site enters. The stratum is `NA` when `strata` is omitted.
#'
#' @details
#' # Working model
#'
#' At each sigma, the function differentiates the mean response on the
#' linear predictor scale with respect to log sigma. It uses the raw kernel
#' mean and the supplied habitat slope. It then regresses the derivative
#' on the focal kernel mean and the nuisance columns, with the supplied
#' weights. The residual sum of squares from that weighted projection is
#' the expected information for log sigma. A derivative that the response
#' columns can absorb leaves zero information. If a nuisance column depends
#' on the focal sigma, its derivative would also be needed. Supply columns
#' that you can hold fixed across these calculations.
#'
#' The calculation assumes independent observations and information weights
#' on the linear predictor scale. For constant-variance Gaussian data these
#' weights are the inverse observation variance. For counts with a log link,
#' use the working expected count for Poisson data, or that count divided by
#' one plus the count over the dispersion for negative binomial (NB2) data.
#' For independent Bernoulli data with a logit link, use the working encounter
#' probability times one minus that probability. Information is conditional
#' on the working model and the prepared spatial support. Use [profile_sigma()]
#' for likelihood support after observing responses.
#'
#' The focal scale is the only scale allowed to change. If the response model
#' also estimates scales for other covariates, the expected information is an
#' upper bound, because uncertainty about those scales is ignored. Supplying
#' those covariates' kernel means as `nuisance` columns lets their
#' coefficients change, but not their scales.
#'
#' # How to read the output
#'
#' Information is measured for log sigma. Its inverse square root approximates
#' the standard error of log sigma that the design would give under the
#' working model. For example, an information of 25 implies a standard error
#' near 0.2, so an approximate 95% interval runs from about sigma / 1.48 to
#' sigma * 1.48, because exp(1.96 * 0.2) is about 1.48. Four times the
#' information halves that standard error. The raw values grow with the
#' squared working slope and with the weights, so compare designs or candidate
#' sites by their ratios. The `final_rank` column should equal `n_terms`. A
#' smaller rank means the response design is aliased at that reference sigma,
#' and its information and gains are not reliable.
#'
#' # Rank or allocate sites
#'
#' Supply site-level arguments in the row order of
#' `kernel_inputs$kernel_dat`. Names on site-length vectors and row names on
#' matrices, when present, must match those point IDs in order.
#'
#' Compare the average of a row in `candidate_gain` to rank a new site over
#' the reference scales. When planning several additions, the function takes
#' the largest available mean gain and recalculates gains after each choice.
#' Named addition counts restrict eligibility to strata with remaining
#' budget. Ties follow the prepared point order. The final candidate gains
#' describe possible further additions without a stratum budget.
#'
#' The mean gain is taken on the information scale. Information is usually
#' much larger at small sigma, where kernel means differ most among sites, so
#' the smallest reference scale tends to decide which sites are added. To give
#' each reference scale equal weight in proportional terms, first call the
#' function without additions, then divide each column of a `weights` matrix
#' by that scale's `initial` information. The search then maximizes the
#' average proportional gain, and `final` reports information relative to
#' the starting design. Information is linear in the weights, so this
#' rescaling changes which sites are chosen but not the ratio of information
#' between two designs at any one scale.
#'
#' @seealso [kernel_prep()], [profile_sigma()], [scale_inference()]
#'
#' @examples
#' data("pts")
#' hab <- terra::rast(system.file("extdata", "hab.tif", package = "multiScaleR"))
#' inputs <- kernel_prep(pts[1:18, ], hab, max_D = 250, verbose = FALSE)
#' plan <- scale_information(inputs, "hab", sigma = c(45, 80),
#'                           selected = 1:6, add = 3L)
#' # Expected information about log sigma before and after adding three sites
#' plan$information
#' # Approximate standard error of log sigma for the final design
#' 1 / sqrt(plan$information$final)
#' # Sites chosen, in order, with the average gain when each was added
#' plan$added
#' @export
scale_information <- function(kernel_inputs, covariate, sigma, nuisance = NULL,
                              weights = 1, slope = 1, selected = NULL, add = 0L,
                              strata = NULL) {
  if (!inherits(kernel_inputs, "multiScaleR_data"))
    stop("Prepare kernel_inputs with kernel_prep() or kernel_prep_by_group().", call. = FALSE)
  if (!is.character(covariate) || length(covariate) != 1L || is.na(covariate) ||
      !covariate %in% names(kernel_inputs$binned$vsum))
    stop("covariate must name a binned kernel mean. Use bin = TRUE in preparation.", call. = FALSE)
  if (!kernel_inputs$kernel %in% c("gaussian", "exp"))
    stop("scale_information() requires the Gaussian or negative exponential kernel.", call. = FALSE)
  if (!is.numeric(sigma) || !is.null(dim(sigma)) || !length(sigma) ||
      any(!is.finite(sigma) | sigma <= 0) || anyDuplicated(sigma) ||
      any(sigma < kernel_inputs$min_D | sigma > kernel_inputs$max_D))
    stop("Supply distinct positive sigma values within the prepared min_D and max_D.", call. = FALSE)
  k <- length(sigma)
  ids <- rownames(kernel_inputs$kernel_dat)
  n <- nrow(kernel_inputs$kernel_dat)
  bins <- kernel_inputs$binned
  bin_ids <- bins$point_ids
  if (length(ids) != n || anyNA(ids) || anyDuplicated(ids) ||
      nrow(bins$vsum[[covariate]]) != n ||
      (!is.null(bin_ids) && !identical(as.character(bin_ids), ids)))
    stop("The kernel bins and prepared site rows are out of alignment. Prepare the sites again.",
         call. = FALSE)

  if (is.null(nuisance)) {
    nuisance <- matrix(1, n, 1L)
  } else {
    if (!is.matrix(nuisance) || !is.numeric(nuisance) || nrow(nuisance) != n ||
        any(!is.finite(nuisance)))
      stop("nuisance must be a finite numeric matrix with one row per site.", call. = FALSE)
    .msr_information_ids(rownames(nuisance), ids, "nuisance")
  }
  if (is.matrix(weights)) {
    if (!identical(dim(weights), c(n, k)))
      stop("The weights matrix must have one row per site and one column per sigma.", call. = FALSE)
    .msr_information_ids(rownames(weights), ids, "weights")
  } else {
    if (!is.null(dim(weights)) || !length(weights) %in% c(1L, n))
      stop("Supply a weight scalar, site vector, or site-by-sigma matrix.", call. = FALSE)
    if (length(weights) == n) .msr_information_ids(names(weights), ids, "weights")
    weights <- matrix(rep_len(weights, n), nrow = n, ncol = k)
  }
  if (!is.numeric(weights) || any(!is.finite(weights) | weights < 0))
    stop("weights must be finite nonnegative numbers.", call. = FALSE)
  if (!is.numeric(slope) || !is.null(dim(slope)) || !length(slope) %in% c(1L, k) ||
      any(!is.finite(slope)))
    stop("Supply a finite slope scalar or one slope per sigma.", call. = FALSE)
  slope <- rep_len(slope, k)

  if (is.null(selected)) selected <- seq_len(n)
  if (is.character(selected)) selected <- match(selected, ids)
  if (!is.numeric(selected) || !is.null(dim(selected)) || !length(selected) ||
      anyNA(selected) || any(!selected %in% seq_len(n)) || anyDuplicated(selected))
    stop("selected must identify distinct prepared sites by position or point ID.", call. = FALSE)
  selected <- as.integer(selected)
  if (!is.null(strata)) {
    if ((!is.character(strata) && !is.factor(strata)) || !is.null(dim(strata)) ||
        length(strata) != n || anyNA(strata) || any(!nzchar(as.character(strata))))
      stop("Supply one nonempty stratum label per prepared site.", call. = FALSE)
    .msr_information_ids(names(strata), ids, "strata")
    strata <- as.character(strata)
  }

  if (!is.numeric(add) || !is.null(dim(add)) || !length(add) ||
      any(!is.finite(add) | add < 0 | add != floor(add)) || sum(add) > n - length(selected))
    stop("add must give nonnegative whole numbers within the available site budget.", call. = FALSE)
  quota <- names(add)
  if (!is.null(quota)) {
    if (is.null(strata) || anyNA(quota) || anyDuplicated(quota) || any(!quota %in% strata))
      stop("Named add counts must identify distinct strata.", call. = FALSE)
    remaining <- match(strata, quota)
    capacity <- tabulate(remaining[-selected], nbins = length(add))
    if (any(add > capacity))
      stop("A stratum has fewer available sites than requested additions.", call. = FALSE)
  } else {
    if (length(add) != 1L) stop("Supply a scalar add count or named stratum counts.", call. = FALSE)
    remaining <- rep(1L, n)
  }

  engine <- .msr_prepare_kernel_engine(bins, covariates = covariate,
    kernel = kernel_inputs$kernel, standardize = FALSE, implementation = "stream")
  curve <- lapply(seq_len(k), function(i) {
    z <- .msr_eval_kernel_engine(engine, log(sigma[i] / kernel_inputs$unit_conv))
    derivative <- slope[i] * z$d_scale[, 1L]
    if (any(!is.finite(derivative)))
      stop("The working slope overflowed the scale derivative.", call. = FALSE)
    list(design = cbind(nuisance, z$value[, 1L]), derivative = derivative)
  })
  evaluate <- function(sites) {
    lapply(seq_len(k), function(i) {
      .msr_information_projection(curve[[i]]$design, curve[[i]]$derivative,
                                  weights[, i], sites)
    })
  }

  fit <- evaluate(selected)
  initial_total <- vapply(fit, function(x) sum(x$contribution, na.rm = TRUE), 0.0)
  initial_rank <- vapply(fit, "[[", 0L, "rank")
  n_terms <- ncol(nuisance) + 1L
  added <- integer(sum(add))
  gains <- numeric(length(added))
  if (length(added) && any(initial_rank < n_terms))
    stop("The initial sites give a rank-deficient response design at a reference sigma.",
         call. = FALSE)
  for (step in seq_along(added)) {
    available <- setdiff(which(!is.na(remaining) & add[remaining] > 0), selected)
    by_sigma <- vapply(fit, function(x) x$gain[available], numeric(length(available)))
    gain <- rowMeans(matrix(by_sigma, nrow = length(available)))
    best <- which.max(gain)
    row <- available[best]
    added[step] <- row
    gains[step] <- gain[best]
    add[remaining[row]] <- add[remaining[row]] - 1L
    selected <- c(selected, row)
    fit <- evaluate(selected)
  }

  site_information <- matrix(vapply(fit, "[[", numeric(n), "contribution"), nrow = n)
  candidate_gain <- matrix(vapply(fit, "[[", numeric(n), "gain"), nrow = n)
  dimnames(site_information) <- dimnames(candidate_gain) <- list(ids, as.character(sigma))
  list(
    information = data.frame(sigma = sigma, initial = initial_total,
                             final = unname(colSums(site_information, na.rm = TRUE)),
                             initial_rank = initial_rank, final_rank = vapply(fit, "[[", 0L, "rank"),
                             n_terms = n_terms),
    site_information = site_information, candidate_gain = candidate_gain, selected = selected,
    added = data.frame(row = added, point_id = ids[added],
                       stratum = if (is.null(strata)) rep(NA_character_, length(added)) else strata[added],
                       gain = gains)
  )
}

.msr_information_ids <- function(supplied, ids, arg) {
  if (!is.null(supplied) && !identical(as.character(supplied), ids))
    stop("The site names of ", arg, " must match the prepared point IDs in order.",
         call. = FALSE)
}

.msr_information_projection <- function(design, derivative, weight, selected) {
  n <- nrow(design)
  scale <- sqrt(weight)
  # Use the QR decomposition for both projection and the added site's
  # leverage. Forming the normal equations would square the condition number.
  weighted_design <- design * scale
  weighted_derivative <- derivative * scale
  if (any(!is.finite(weighted_design)) || any(!is.finite(weighted_derivative)))
    stop("The working model and weights overflowed the information calculation.", call. = FALSE)
  qr_design <- qr(weighted_design[selected, , drop = FALSE])
  y <- weighted_derivative[selected]
  contribution <- gain <- rep(NA_real_, n)
  contribution[selected] <- qr.resid(qr_design, y)^2
  candidate <- setdiff(seq_len(n), selected)
  if (length(candidate) && qr_design$rank == ncol(design)) {
    x <- weighted_design[candidate, , drop = FALSE]
    lower <- t(qr.R(qr_design))
    leverage <- colSums(forwardsolve(lower, t(x[, qr_design$pivot, drop = FALSE]))^2)
    residual <- weighted_derivative[candidate] - drop(x %*% qr.coef(qr_design, y))
    gain[candidate] <- (residual / sqrt(1 + leverage))^2
  }
  if (!is.finite(sum(contribution[selected])) || any(is.infinite(gain) | is.nan(gain)))
    stop("The working design overflowed the information calculation.", call. = FALSE)
  list(contribution = contribution, gain = gain, rank = qr_design$rank)
}

