# The grid start of the refit backend (start_strategy = "grid", the default
# for smooth kernels): candidate starts on a coarse log grid, the log-scale
# search with a limited first step, its Hessian, and the parallel path.

test_that("the start grid spans the search box evenly on the log scale", {
  g1 <- .msr_start_grid(0.02, 1, 1L, 0.275)
  expect_equal(dim(g1), c(7L, 1L))
  expect_equal(diff(log(g1[, 1])), rep(log(50) / 6, 6))
  # The end values are the bounds exactly, so a start there is on a bound.
  lo <- 10 / 250
  ends <- .msr_start_grid(lo, 1, 1L, 0.275)[c(1, 7), 1]
  expect_identical(ends, c(lo, 1))

  g2 <- .msr_start_grid(c(0.02, 0.02), c(1, 1), 2L, c(0.275, 0.275))
  expect_equal(dim(g2), c(25L, 2L))
  expect_equal(nrow(unique(g2)), 25L)

  g3 <- .msr_start_grid(rep(0.02, 3), rep(1, 3), 3L, rep(0.275, 3))
  expect_equal(dim(g3), c(125L, 3L))

  # Shapes of the expow kernel stay at their starting values.
  ge <- .msr_start_grid(c(0.02, 0.02, 0.75, 0.75), c(1, 1, 50, 50), 2L,
                        c(0.275, 0.275, 2, 2))
  expect_equal(dim(ge), c(25L, 4L))
  expect_true(all(ge[, 3:4] == 2))
})

# An objective with its minimum at 0.14, a weak dip at the lower bound, and a
# steep slope at the default start, like the likelihood surfaces where the
# single start missed the best optimum.
toy_objective <- function(x) {
  t <- log(x[1] / 0.14)
  10 * (1 - exp(-t^2 / 0.5)) - 6 * exp(-((x[1] - 0.02) / 0.005)^2)
}
serial_search <- function(u0, fn, lower, upper, control) {
  stats::optim(u0, fn, method = "L-BFGS-B", lower = lower, upper = upper,
               control = control)
}
toy_values <- function(points) vapply(points, toy_objective, numeric(1))

test_that("the log-scale search does not jump over the peak to a bound", {
  # A search on the scale of sigma takes the raw negative gradient as its
  # first step, lands on the lower bound, and stops in the dip there.
  single <- stats::optim(0.275, toy_objective, method = "L-BFGS-B",
                         lower = 0.02, upper = 1)
  expect_equal(single$par, 0.02, tolerance = 1e-3)

  logged <- .msr_log_search(0.275, NULL, toy_values, serial_search,
                            lower = 0.02, upper = 1, n_log = 1L)
  expect_equal(logged$par, 0.14, tolerance = 1e-4)
  expect_lt(logged$value, single$value - 3)
  # The Hessian is the one optim(hessian = TRUE) returns at the same point.
  expect_identical(unname(logged$hessian),
                   unname(stats::optimHess(logged$par, toy_objective)))
})

test_that("the log-scale search keeps shapes on their own scale", {
  f2 <- function(x) toy_objective(x[1]) + (x[2] - 3)^2
  res <- .msr_log_search(c(0.275, 2), NULL,
                         function(points) vapply(points, f2, numeric(1)),
                         serial_search, lower = c(0.02, 0.75),
                         upper = c(1, 50), n_log = 1L)
  expect_equal(res$par, c(0.14, 3), tolerance = 1e-4)
})

test_that("a search that never moves returns its start exactly", {
  flat <- .msr_log_search(0.3, NULL, function(points) rep(5, length(points)),
                          serial_search, lower = 0.02, upper = 1, n_log = 1L)
  expect_identical(flat$par, 0.3)
  expect_equal(unname(flat$counts[1L]), 1L)
})

# A search that reports L-BFGS-B's line-search error on chosen calls, as
# R-hub's gcc16 platform did at the optimum of a cross-validation fold.
line_search_stop <- function(stop_calls, worse = FALSE) {
  calls <- 0L
  search <- function(u0, fn, lower, upper, control) {
    calls <<- calls + 1L
    res <- serial_search(u0, fn, lower, upper, control)
    if (calls %in% stop_calls) {
      res$convergence <- 52L
      res$message <- "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH"
    }
    if (worse && calls == 2L) res$value <- res$value + 1
    res
  }
  list(search = search, calls = function() calls)
}

test_that("a line-search stop gets one restart from its solution", {
  # The restart converges: its result replaces the stop.
  once <- line_search_stop(1L)
  res <- .msr_log_search(0.275, NULL, toy_values, once$search,
                         lower = 0.02, upper = 1, n_log = 1L)
  expect_identical(once$calls(), 2L)
  expect_identical(res$convergence, 0L)
  expect_match(res$message, "^restarted after line-search stop: ERROR")
  expect_equal(res$par, 0.14, tolerance = 1e-4)

  # The restart stops the same way without lowering the value: converged.
  twice <- line_search_stop(1:2)
  res2 <- .msr_log_search(0.275, NULL, toy_values, twice$search,
                          lower = 0.02, upper = 1, n_log = 1L)
  expect_identical(twice$calls(), 2L)
  expect_identical(res2$convergence, 0L)
  expect_equal(res2$par, res$par)

  # A restart that ends higher is discarded, so the stop is still reported.
  worse <- line_search_stop(1L, worse = TRUE)
  res3 <- .msr_log_search(0.275, NULL, toy_values, worse$search,
                          lower = 0.02, upper = 1, n_log = 1L)
  expect_identical(worse$calls(), 2L)
  expect_identical(res3$convergence, 52L)
  expect_identical(res3$message, "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH")

  # A converged search is not restarted.
  clean <- line_search_stop(integer())
  .msr_log_search(0.275, NULL, toy_values, clean$search,
                  lower = 0.02, upper = 1, n_log = 1L)
  expect_identical(clean$calls(), 1L)

  # A stop at the start itself is not restarted: the restart would repeat it,
  # and the start-stall diagnostic needs the original code.
  calls <- 0L
  frozen <- function(u0, fn, lower, upper, control) {
    calls <<- calls + 1L
    list(par = u0, value = fn(u0), counts = c(`function` = 21L, gradient = 21L),
         convergence = 52L, message = "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH")
  }
  res4 <- .msr_log_search(0.275, NULL, toy_values, frozen,
                          lower = 0.02, upper = 1, n_log = 1L)
  expect_identical(calls, 1L)
  expect_identical(res4$convergence, 52L)
  expect_identical(res4$par, 0.275)
})

test_that("failed grid points never win, and an all-failed grid keeps the default start", {
  candidates <- .msr_start_grid(0.02, 1, 1L, 0.275)
  values <- function(points) {
    v <- vapply(points, toy_objective, numeric(1))
    v[2] <- 1e6^10    # a failed refit
    v[3] <- NaN
    v
  }
  chosen <- .msr_choose_grid_start(candidates, values, fallback = 0.275,
                                   fallback_value = 99, unit_conv = 500,
                                   covariates = "hab")
  scores <- toy_values(lapply(seq_len(7), function(i) candidates[i, ]))
  scores[2:3] <- Inf
  expect_identical(chosen$par, candidates[which.min(scores), ])
  expect_identical(chosen$diagnostic$method, "grid")
  expect_equal(chosen$diagnostic$points, 7L)
  expect_named(chosen$diagnostic$grid, c("hab", "log_likelihood"))
  expect_equal(chosen$diagnostic$grid$hab, candidates[, 1] * 500)
  expect_true(all(is.infinite(chosen$diagnostic$grid$log_likelihood[2:3])))

  failed <- .msr_choose_grid_start(candidates,
                                   function(points) rep(1e6^10, length(points)),
                                   fallback = 0.275, fallback_value = 99,
                                   unit_conv = 500, covariates = "hab")
  expect_identical(failed$par, 0.275)
  expect_identical(failed$value, 99)
})

test_that("a grid start on a bound that stays there is not flagged", {
  # An optimum at the smallest scale: the search stops at once, legitimately.
  at_bound <- list(par = c(0.04, 0.04), value = 10,
                   counts = c(`function` = 1L, gradient = 1L))
  lower <- rep(10 / 250, 2)
  start <- .msr_start_grid(lower, c(1, 1), 2L, c(0.275, 0.275))[1, ]
  expect_null(.msr_start_stall_diagnostic(at_bound, start = start, lower = lower,
                                          upper = c(1, 1), unit_conv = 250,
                                          covariates = c("a", "b"), hard_only = FALSE,
                                          screened = FALSE, grid = TRUE))
})

test_that("a grid start that never moves is flagged with the grid remedy", {
  stalled <- list(par = 0.3, value = 10, counts = c(`function` = 1L, gradient = 1L))
  diag <- .msr_start_stall_diagnostic(stalled, start = 0.3, lower = 0.02, upper = 1,
                                      unit_conv = 500, covariates = "hab",
                                      hard_only = FALSE, screened = FALSE, grid = TRUE)
  expect_true(diag$screened)
  expect_identical(diag$reason, "no_progress")
  expect_match(diag$message, "did not move from the grid start")
  expect_match(diag$message, "several `par` values")
  expect_no_match(diag$message, "screen_n_sigma")
})

test_that("the default refit fit starts from the grid and reports it", {
  fix <- make_core_fixture()
  fit <- suppressWarnings(multiScale_optim(fix$fitted_mod, fix$kernel_inputs,
                                           verbose = FALSE))
  single <- suppressWarnings(multiScale_optim(fix$fitted_mod, fix$kernel_inputs,
                                              verbose = FALSE,
                                              start_strategy = "single"))
  grid <- diagnostics(fit)$start_grid
  expect_identical(grid$method, "grid")
  expect_equal(grid$points, 7L)
  expect_named(grid$grid, c("cont1", "log_likelihood"))
  expect_null(diagnostics(single)$start_grid)
  # The search climbs from the best grid point, and here reaches the same
  # optimum as the single start.
  ll <- as.numeric(stats::logLik(fit$opt_mod))
  expect_gte(ll, max(grid$grid$log_likelihood) - 1e-8)
  expect_equal(ll, as.numeric(stats::logLik(single$opt_mod)), tolerance = 1e-6)
  expect_equal(fit$scale_est$Mean, single$scale_est$Mean, tolerance = 1e-3)
  # A supplied par skips the grid.
  given <- suppressWarnings(multiScale_optim(fix$fitted_mod, fix$kernel_inputs,
                                             par = 0.2, verbose = FALSE))
  expect_null(diagnostics(given)$start_grid)
  # The analytic backends keep their own multi-start search.
  expect_error(multiScale_optim(fix$fitted_mod, fix$kernel_inputs,
                                backend = "profile_glm", n_cores = 1,
                                start_strategy = "grid", verbose = FALSE),
               "start_strategy = 'single'")
})

test_that("a model that optimizes a hard radius keeps the single start by default", {
  skip_on_cran()
  # An estimated landscape-metric radius has a stepped likelihood, which the
  # grid start was not checked on.
  set.seed(7)
  r <- terra::rast(matrix(sample(1:3, 30 * 30, replace = TRUE),
                          nrow = 30, ncol = 30))
  terra::crs(r) <- "EPSG:26915"
  names(r) <- "landcover"
  pts <- terra::vect(cbind(runif(22, 6, 24), runif(22, 6, 24)),
                     type = "points", crs = terra::crs(r))
  vars <- msr_vars(edge = landscape_var("landcover", metric = "ed"))
  prepared <- kernel_prep(pts, r, max_D = 5, sigma = 3, scale_vars = vars,
                          bin = FALSE, verbose = FALSE)
  dat <- data.frame(y = rnorm(22) + prepared$kernel_dat$edge,
                    prepared$kernel_dat)
  initial <- lm(y ~ edge, data = dat)
  by_default <- suppressWarnings(multiScale_optim(initial, prepared, n_cores = 1,
                                                  verbose = FALSE))
  single <- suppressWarnings(multiScale_optim(initial, prepared, n_cores = 1,
                                              verbose = FALSE,
                                              start_strategy = "single"))
  expect_null(diagnostics(by_default)$start_grid)
  expect_identical(by_default$optim_results$par, single$optim_results$par)
  # Requested explicitly, the grid still runs.
  requested <- suppressWarnings(multiScale_optim(initial, prepared, n_cores = 1,
                                                 verbose = FALSE,
                                                 start_strategy = "grid"))
  expect_identical(diagnostics(requested)$start_grid$method, "grid")
})

test_that("the parallel grid search evaluates on the workers and matches the serial fit", {
  skip_on_cran()
  fix <- make_core_fixture()
  serial <- suppressWarnings(multiScale_optim(fix$fitted_mod, fix$kernel_inputs,
                                              verbose = FALSE))
  captured <- new.env(parent = emptyenv())
  captured$points <- 0L
  on.exit(rm(list = ls(.msr_worker_state, all.names = TRUE),
             envir = .msr_worker_state), add = TRUE)
  # Run the "workers" in this session: store the payload here, evaluate the
  # worker objectives locally, and let optim() stand in for optimParallel().
  parallel_fit <- suppressWarnings(with_mocked_bindings(
    multiScale_optim(fix$fitted_mod, fix$kernel_inputs, n_cores = 2,
                     PSOCK = TRUE, verbose = FALSE),
    makeCluster = function(...) "cl",
    setDefaultCluster = function(cl = NULL) invisible(NULL),
    cluster_prep = function(model, cl) "stats",
    .msr_stop_unsafe_parallel_ram = function(...) invisible(NULL),
    .msr_prepare_workers = function(cl, payload, probe_par, probe_value = NULL) {
      .msr_set_worker_payload(payload)
      invisible(NULL)
    },
    .msr_parallel_values = function(cl, points) {
      captured$points <- captured$points + length(points)
      vapply(points, .msr_worker_objective, numeric(1))
    },
    optimParallel = function(par, fn, ..., lower, upper, control, parallel) {
      captured$fn <- fn
      captured$dots <- names(list(...))
      captured$control <- control
      stats::optim(par, fn, ..., method = "L-BFGS-B", lower = lower,
                   upper = upper, control = control)
    },
    stopCluster = function(cl) invisible(NULL),
    .package = "multiScaleR"))

  expect_identical(captured$fn, .msr_worker_objective_log)
  expect_identical(captured$dots, "n_log")
  expect_true(captured$control$fnscale > 1)
  # 7 grid points, 2 for the start gradient, and 4 for the Hessian.
  expect_identical(captured$points, 13L)
  expect_identical(parallel_fit$scale_est, serial$scale_est)
  expect_identical(parallel_fit$optim_results$hessian, serial$optim_results$hessian)
  expect_identical(diagnostics(parallel_fit)$start_grid, diagnostics(serial)$start_grid)
})

test_that("the grid start recovers an optimum the single start missed", {
  skip_on_cran()
  # Replicate 288 of the one-scale count scenario (150 sites) of the
  # 2026-11-30 coverage simulation. The single start jumps from 137.5 m to
  # the 10 m bound and stops there, 2.8 log-likelihood units short.
  land <- sim_rast(dim = 150, resolution = 10, user_seed = 11)[["cont2"]]
  names(land) <- "habA"
  sim <- sim_dat(alpha = 0.5, beta = 0.5, kernel = "gaussian", sigma = 60,
                 type = "count", n_points = 150, raster_stack = land,
                 max_D = 500, user_seed = 300288)
  inputs <- kernel_prep(pts = sim$pts, raster_stack = land, max_D = 500,
                        kernel = "gaussian", verbose = FALSE)
  df <- sim$df
  rownames(df) <- rownames(inputs$kernel_dat)
  model <- glm(y ~ habA, family = poisson(), data = df)
  single <- suppressWarnings(multiScale_optim(model, inputs, verbose = FALSE,
                                              start_strategy = "single"))
  fit <- suppressWarnings(multiScale_optim(model, inputs, verbose = FALSE))
  expect_equal(single$scale_est$Mean, 10)
  expect_gt(fit$scale_est$Mean, 40)
  expect_gt(as.numeric(stats::logLik(fit$opt_mod)),
            as.numeric(stats::logLik(single$opt_mod)) + 2.5)
})
