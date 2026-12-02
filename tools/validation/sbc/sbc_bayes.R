# Simulation-based calibration (SBC) of multiScale_bayes() computations.
#
# Developer script, not part of the package: tools/validation is in
# .Rbuildignore and nothing here is exported. Load multiScaleR first (the
# build you want to check), then source both files from the package root:
#
#   source("tools/validation/sbc/sbc_stats.R")
#   source("tools/validation/sbc/sbc_bayes.R")
#
# sbc_bayes() repeats four steps for each simulation i:
#   1. draw every parameter from the priors (simulate_bayes_prior() with
#      return_parameters = TRUE),
#   2. simulate a response from those parameters,
#   3. refit the simulated data with the same priors and computation, and
#   4. rank each true test quantity among thinned posterior draws.
# summary() tests the ranks for uniformity and reports interval coverage;
# plot() draws ECDF-difference or rank-histogram panels. README.md in this
# folder explains the output, the cost, and the 2026-11-30 results.

# Run SBC for one model and one computation.
#
# formula, inputs, data, scales, family, row_id, priors: as in
#   multiScale_bayes(). `data` supplies the design (covariates, groups, row
#   IDs); its response column is replaced in every simulation, but it must be
#   valid for the family so the model can be prepared (0/1 for binomial).
# method: the computation to check.
# nsim: number of simulations; simulations: the indices to run now, so a long
#   run can be split across processes and combined with sbc_collect().
# thin: number of posterior draws each true value is ranked among, so ranks
#   take thin + 1 values.
# seed: base seed. Simulation i uses its own seeds from sbc_seeds(seed, i)
#   unless `seeds` is a function(i) returning c(simulate =, fit =, rank =).
# out_dir: optional folder for one RDS file per simulation. Existing files
#   are reused, so an interrupted run resumes where it stopped.
# ...: further arguments for every multiScale_bayes() fit, such as chains,
#   iter, control, laplace_draws, or cores.
sbc_bayes <- function(formula, inputs, data, scales = NULL,
                      family = c("nbinom2", "poisson", "binomial", "gaussian"),
                      row_id = NULL, priors = list(),
                      method = c("sample", "slice", "laplace", "marginal"),
                      nsim = 200L, thin = 99L, seed = 1L,
                      simulations = seq_len(nsim), seeds = NULL,
                      out_dir = NULL, verbose = TRUE, ...) {
  family <- match.arg(family)
  method <- match.arg(method)
  stopifnot(thin >= 1, length(simulations) >= 1, all(simulations >= 1))
  response <- all.vars(formula[[2L]])
  if (length(response) != 1L || !response %in% names(data))
    stop("sbc_bayes() needs one response column in data; cbind() responses are not supported.",
         call. = FALSE)
  # One preparation fixes the design, the full priors, and the parameter layout.
  prepared <- multiScaleR::multiScale_bayes(formula, inputs, data, scales = scales,
    family = family, row_id = row_id, priors = priors, method = "prepare")
  if (is.null(seeds)) seeds <- function(i) sbc_seeds(seed, i)
  if (!is.null(out_dir)) dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  settings <- list(formula = formula, scales = scales, family = family, method = method,
    priors = prepared$specification$priors, thin = thin, seed = seed,
    arguments = list(...), multiScaleR = as.character(utils::packageVersion("multiScaleR")))
  records <- vector("list", length(simulations))
  for (k in seq_along(simulations)) {
    i <- simulations[k]
    file <- if (!is.null(out_dir)) file.path(out_dir, sprintf("sim_%05d.rds", i))
    if (!is.null(file) && file.exists(file)) {
      records[[k]] <- readRDS(file)
      next
    }
    s <- seeds(i)
    # Steps 1 and 2: parameters from the priors and one response from them
    sim <- multiScaleR::simulate_bayes_prior(prepared, nsim = 1, seed = s[["simulate"]],
                                             return_parameters = TRUE)
    truth <- sim$parameters[[1L]]
    data_i <- data
    data_i[[response]] <- sim$responses[[1L]]
    # Step 3: refit with the same priors and computation. Warnings are kept
    # and counted; an error is recorded and the simulation is not ranked.
    warnings <- character()
    started <- proc.time()[["elapsed"]]
    fit <- withCallingHandlers(
      tryCatch(multiScaleR::multiScale_bayes(formula, inputs, data_i, scales = scales,
        family = family, row_id = row_id, priors = priors, method = method,
        seed = s[["fit"]], ...), error = function(e) e),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    seconds <- proc.time()[["elapsed"]] - started
    ok <- !inherits(fit, "error")
    # Step 4: ranks, interval indicators, and posterior summaries
    ranks <- NULL
    score_error <- NA_character_
    if (ok) {
      ranks <- tryCatch(sbc_score(fit, truth, thin, s[["rank"]]), error = function(e) e)
      if (inherits(ranks, "error")) {
        score_error <- conditionMessage(ranks)
        ranks <- NULL
      }
    }
    y <- sim$responses[[1L]]
    row <- data.frame(simulation = i, seed_simulate = s[["simulate"]], seed_fit = s[["fit"]],
      seconds = seconds, error = if (ok) NA_character_ else conditionMessage(fit),
      score_error = score_error, n_warnings = length(warnings),
      sbc_fit_diagnostics(if (ok) fit), y_mean = mean(y), y_zero = mean(y == 0),
      stringsAsFactors = FALSE)
    records[[k]] <- list(row = row, warnings = unique(warnings),
                         ranks = if (!is.null(ranks)) cbind(simulation = i, ranks))
    if (!is.null(file)) saveRDS(records[[k]], file)
    if (verbose)
      message(sprintf("simulation %d: %.1f s, %s", i, seconds, if (!ok) "error" else
        if (isTRUE(row$passed)) "passed its own checks" else "did not pass its own checks"))
    rm(fit)
  }
  sbc_combine(records, settings)
}

# Distinct, reproducible seeds for the simulation, the fit, and the random
# tie-breaking of ranks in simulation i. They depend only on seed and i, so
# runs over different simulation indices can be combined.
sbc_seeds <- function(seed, i) {
  base <- (seed * 1000003 + 3 * i) %% 2147483644
  c(simulate = as.integer(base + 1), fit = as.integer(base + 2), rank = as.integer(base + 3))
}

# Combine per-simulation records into one object of class multiScaleR_sbc.
sbc_combine <- function(records, settings = list()) {
  records <- Filter(Negate(is.null), records)
  fits <- do.call(rbind, lapply(records, `[[`, "row"))
  fits <- fits[order(fits$simulation), , drop = FALSE]
  rownames(fits) <- NULL
  ranks <- do.call(rbind, lapply(records, `[[`, "ranks"))
  warnings <- do.call(rbind, lapply(records, function(r) if (length(r$warnings))
    data.frame(simulation = r$row$simulation, message = r$warnings, stringsAsFactors = FALSE)))
  structure(list(ranks = ranks, fits = fits, warnings = warnings, settings = settings),
            class = "multiScaleR_sbc")
}

# Read every simulation file in out_dir, for runs split across processes.
sbc_collect <- function(out_dir, settings = list()) {
  files <- list.files(out_dir, pattern = "^sim_[0-9]+\\.rds$", full.names = TRUE)
  if (!length(files)) stop("No simulation files in ", out_dir, call. = FALSE)
  sbc_combine(lapply(files, readRDS), settings)
}

# Test quantities for one parameter list: every response coefficient, every
# scale coefficient (internal log-distance units), each log group SD and the
# log dispersion, the log scale (map units) of every group of a predictor
# with several groups, the standardized scale group effects, the first three
# standardized response effects, and the joint log likelihood of the data
# (Modrak et al. 2025). Ranks are invariant to monotone transforms, so log
# scales stand for scales and log SDs for SDs.
sbc_quantities <- function(spec, par, loglik = TRUE) {
  out <- stats::setNames(par$beta, paste0("beta:", spec$beta_names))
  add <- function(x, prefix) if (length(x)) stats::setNames(x, paste0(prefix, seq_along(x)))
  out <- c(out, add(par$scale_beta, "scale_beta:"), add(par$log_scale_sd, "log_scale_sd:"),
           add(par$log_response_sd, "log_response_sd:"))
  if (length(par$log_dispersion))
    out <- c(out, log_dispersion = par$log_dispersion)
  for (nm in names(spec$scales)) {
    sm <- spec$scales[[nm]]
    if (length(sm$representatives) > 1L) {
      ls <- multiScaleR:::.msr_bayes_log_scale(sm, par)[sm$representatives] +
        log(spec$unit_conv)
      out <- c(out, stats::setNames(ls, paste0("log_sigma:", nm, ":", sm$labels)))
    }
  }
  out <- c(out, add(par$scale_z, "scale_z:"),
           add(par$response_z[seq_len(min(3L, length(par$response_z)))], "response_z:"))
  if (loglik) {
    eta <- multiScaleR:::.msr_bayes_components(spec, par)$eta
    out <- c(out, loglik = sum(multiScaleR:::.msr_scale_response_loglik(spec$family,
      spec$y, eta, par$log_dispersion, spec$trials, FALSE)))
  }
  out
}

# L parameter lists thinned from a fit: spread evenly within each chain for
# NUTS and slice sampling, or evenly across the independent or resampled
# draws of the approximations.
sbc_thinned_pars <- function(fit, L) {
  spec <- fit$specification
  blocks <- names(spec$parameters)
  sizes <- lengths(spec$parameters)
  if (!is.null(fit$chains) || !is.null(fit$sampler)) {
    a <- multiScaleR:::.msr_bayes_fit_chains(fit)
    S <- dim(a)[1]
    C <- dim(a)[2]
    per <- ceiling(L / C)
    idx <- do.call(rbind, lapply(seq_len(C), function(ch)
      cbind(round(seq(S / per, S, length.out = per)), ch)))[seq_len(L), , drop = FALSE]
    vals <- t(apply(idx, 1L, function(r) a[r[1L], r[2L], seq_len(sum(sizes))]))
  } else {
    M <- do.call(cbind, fit$draws[blocks])
    vals <- M[unique(round(seq(1, nrow(M), length.out = L))), , drop = FALSE]
  }
  lapply(seq_len(nrow(vals)), function(i) {
    v <- vals[i, ]
    p <- spec$parameters
    pos <- 0L
    for (k in seq_along(blocks)) {
      if (sizes[k]) p[[blocks[k]]] <- unname(v[pos + seq_len(sizes[k])])
      pos <- pos + sizes[k]
    }
    p
  })
}

# Quantities (without the log likelihood) for every retained draw, used for
# interval coverage and posterior summaries.
sbc_all_draw_quantities <- function(fit) {
  spec <- fit$specification
  template <- sbc_quantities(spec, multiScaleR:::.msr_bayes_draw(fit, 1L), loglik = FALSE)
  t(vapply(seq_len(nrow(fit$draws$beta)), function(i)
    sbc_quantities(spec, multiScaleR:::.msr_bayes_draw(fit, i), loglik = FALSE), template))
}

# Ranks, central 50% and 95% interval indicators, and posterior means and SDs
# for one fit. Ties between a draw and the truth (resampled importance draws)
# are broken at random with rank_seed; the caller's RNG state is restored.
sbc_score <- function(fit, truth, L, rank_seed) {
  spec <- fit$specification
  q_true <- sbc_quantities(spec, truth, loglik = TRUE)
  q_thin <- t(vapply(sbc_thinned_pars(fit, L), function(p)
    sbc_quantities(spec, p, loglik = TRUE), q_true))
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(rank_seed)
  rank <- vapply(names(q_true), function(k) {
    ties <- sum(q_thin[, k] == q_true[k])
    sum(q_thin[, k] < q_true[k]) + if (ties) sample.int(ties + 1L, 1L) - 1L else 0L
  }, 0)
  q_all <- sbc_all_draw_quantities(fit)
  keys <- colnames(q_all)
  cover <- function(level) {
    out <- stats::setNames(rep(NA, length(q_true)), names(q_true))
    lo <- apply(q_all, 2L, stats::quantile, (1 - level) / 2, names = FALSE)
    hi <- apply(q_all, 2L, stats::quantile, (1 + level) / 2, names = FALSE)
    out[keys] <- q_true[keys] >= lo & q_true[keys] <= hi
    # The log likelihood depends on the data and the draw; its intervals use
    # the thinned draws.
    ll <- stats::quantile(q_thin[, "loglik"], c((1 - level) / 2, (1 + level) / 2), names = FALSE)
    out["loglik"] <- q_true["loglik"] >= ll[1L] && q_true["loglik"] <= ll[2L]
    out
  }
  post_mean <- post_sd <- stats::setNames(rep(NA_real_, length(q_true)), names(q_true))
  post_mean[keys] <- colMeans(q_all)
  post_sd[keys] <- apply(q_all, 2L, stats::sd)
  post_mean["loglik"] <- mean(q_thin[, "loglik"])
  post_sd["loglik"] <- stats::sd(q_thin[, "loglik"])
  data.frame(quantity = names(q_true), truth = unname(q_true), rank = unname(rank),
    thin = nrow(q_thin), cover50 = unname(cover(0.5)), cover95 = unname(cover(0.95)),
    post_mean = unname(post_mean), post_sd = unname(post_sd), stringsAsFactors = FALSE)
}

# Stored diagnostics of one fit in one row; NA for a fit that failed.
sbc_fit_diagnostics <- function(fit = NULL) {
  out <- list(passed = NA, divergences = NA_real_, treedepth_hits = NA_real_,
    min_ebfmi = NA_real_, max_rhat = NA_real_, min_ess_bulk = NA_real_,
    min_ess_tail = NA_real_)
  d <- fit$diagnostics
  if (is.null(d)) return(as.data.frame(out))
  if (is.logical(d$passed) && length(d$passed) == 1L) out$passed <- d$passed
  if (!is.null(d$divergences)) out$divergences <- d$divergences
  if (!is.null(d$max_treedepth_hits)) out$treedepth_hits <- d$max_treedepth_hits
  if (!is.null(d$ebfmi)) out$min_ebfmi <- min(d$ebfmi)
  if (is.data.frame(d$parameters) && nrow(d$parameters)) {
    out$max_rhat <- max(d$parameters$rhat, na.rm = TRUE)
    out$min_ess_bulk <- min(d$parameters$ess_bulk, na.rm = TRUE)
    out$min_ess_tail <- min(d$parameters$ess_tail, na.rm = TRUE)
  }
  as.data.frame(out)
}

# Rank uniformity and coverage for every test quantity, plus fit outcomes and
# cost. passed_only = TRUE keeps the simulations whose fits passed their own
# checks; report both, because conditioning on success can bias the check.
# A quantity is flagged when its ECDF p-value is below 0.05, and below 0.05
# divided by the number of quantities (Bonferroni).
summary.multiScaleR_sbc <- function(object, passed_only = FALSE, M = 4000L, ...) {
  sc <- object$ranks
  if (is.null(sc) || !nrow(sc)) stop("No simulation was ranked.", call. = FALSE)
  if (passed_only)
    sc <- sc[sc$simulation %in% object$fits$simulation[object$fits$passed %in% TRUE], ]
  u <- do.call(rbind, lapply(split(sc, factor(sc$quantity, unique(sc$quantity))), function(d) {
    L <- d$thin[1L]
    if (any(d$thin != L)) stop("Ranks of ", d$quantity[1L], " use different numbers of draws.",
                               call. = FALSE)
    et <- sbc_ecdf_test(d$rank, L, M)
    ch <- sbc_chisq_ranks(d$rank, L)
    sh <- sbc_rank_shape(d$rank, L)
    c50 <- sbc_coverage(d$cover50)
    c95 <- sbc_coverage(d$cover95)
    data.frame(quantity = d$quantity[1L], N = nrow(d), p_ecdf = et[["p_ecdf"]],
      p_ecdf_mcse = et[["p_ecdf_mcse"]], p_chisq = ch[["p_chisq"]],
      mean_u = sh[["mean_u"]], mean_u_mcse = sh[["mean_u_mcse"]],
      var_ratio = sh[["var_ratio"]], var_ratio_mcse = sh[["var_ratio_mcse"]],
      cover50 = c50[["coverage"]], cover50_mcse = c50[["mcse"]],
      cover95 = c95[["coverage"]], cover95_mcse = c95[["mcse"]], stringsAsFactors = FALSE)
  }))
  rownames(u) <- NULL
  u$flag_005 <- u$p_ecdf < 0.05
  u$flag_bonferroni <- u$p_ecdf < 0.05 / nrow(u)
  f <- object$fits
  outcome <- data.frame(simulations = nrow(f), errors = sum(!is.na(f$error)),
    ranked = length(unique(sc$simulation)), passed_own_checks = sum(f$passed %in% TRUE),
    fits_with_divergences = sum(f$divergences > 0, na.rm = TRUE),
    seconds_median = stats::median(f$seconds), seconds_mean = mean(f$seconds),
    seconds_p90 = unname(stats::quantile(f$seconds, 0.9)), seconds_max = max(f$seconds))
  structure(list(uniformity = u, outcome = outcome, passed_only = passed_only,
                 settings = object$settings), class = "summary.multiScaleR_sbc")
}

print.summary.multiScaleR_sbc <- function(x, digits = 3, ...) {
  cat("SBC of method =", dQuote(x$settings$method, FALSE),
      if (x$passed_only) "(fits that passed their own checks)" else "(all ranked fits)", "\n")
  print(x$outcome, digits = digits, row.names = FALSE)
  cat("\n")
  print(x$uniformity[c("quantity", "N", "p_ecdf", "mean_u", "var_ratio", "cover50",
                       "cover95", "flag_bonferroni")], digits = digits, row.names = FALSE)
  if (any(x$uniformity$N < 50))
    cat("\nFewer than 50 ranks for some quantities: only large errors are detectable.\n")
  invisible(x)
}

# ECDF-difference panels with the simultaneous 95% band (type = "ecdf"), or
# rank histograms with a pointwise 99% binomial band (type = "hist"), one
# panel per quantity. The standardized group effects are left out unless
# requested. Draws on the current device.
plot.multiScaleR_sbc <- function(x, quantities = NULL, type = c("ecdf", "hist"), ...) {
  type <- match.arg(type)
  sc <- x$ranks
  if (is.null(quantities))
    quantities <- grep("^(scale_z|response_z):", unique(sc$quantity), value = TRUE, invert = TRUE)
  nc <- min(4L, length(quantities))
  old <- graphics::par(mfrow = c(ceiling(length(quantities) / nc), nc),
                       mar = c(3.2, 3.2, 2.2, 0.6), mgp = c(2, 0.6, 0))
  on.exit(graphics::par(old), add = TRUE)
  for (q in quantities) {
    r <- sc$rank[sc$quantity == q]
    L <- sc$thin[sc$quantity == q][1L]
    N <- length(r)
    p <- sbc_ecdf_test(r, L)[["p_ecdf"]]
    label <- sprintf("%s (%s)", q, if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p))
    if (type == "ecdf") {
      band <- sbc_ecdf_band(N, L)
      diffs <- cumsum(tabulate(r + 1L, nbins = L + 1L))[seq_len(L)] / N - band$z
      graphics::plot(NA, xlim = c(0, 1), ylim = range(c(band$lower, band$upper, diffs)) * 1.05,
                     xlab = "Fractional rank", ylab = "ECDF difference", main = label,
                     cex.main = 0.85, font.main = 1)
      graphics::polygon(c(band$z, rev(band$z)), c(band$lower, rev(band$upper)),
                        col = "grey88", border = NA)
      graphics::abline(h = 0, col = "grey40")
      graphics::lines(band$z, diffs, col = "#2a78d6", lwd = 2)
    } else {
      B <- c(20L, 10L, 5L, 4L, 2L)
      B <- B[(L + 1L) %% B == 0L][1L]
      if (is.na(B)) B <- L + 1L          # one bin per rank value
      counts <- tabulate(r %/% ((L + 1L) %/% B) + 1L, nbins = B)
      lo <- stats::qbinom(0.005, N, 1 / B)
      hi <- stats::qbinom(0.995, N, 1 / B)
      graphics::plot(NA, xlim = c(0, B), ylim = c(0, max(hi, counts) * 1.1),
                     xlab = "Rank bin", ylab = "Count", main = label,
                     cex.main = 0.85, font.main = 1)
      graphics::rect(0, lo, B, hi, col = "grey88", border = NA)
      graphics::abline(h = N / B, col = "grey40")
      graphics::rect(seq_len(B) - 0.9, 0, seq_len(B) - 0.1, counts, col = "#2a78d6", border = NA)
    }
  }
  invisible(x)
}
