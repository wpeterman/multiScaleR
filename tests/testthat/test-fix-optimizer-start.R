# A default refit search that never leaves its starting values must say so.
# Two causes share one signature (L-BFGS-B stops after one evaluation with a
# zero finite-difference gradient): every optimized scale is a hard radius, so
# the likelihood changes in steps, or every refit at the start fails and
# returns the penalty value.

running_example <- function(kernel) {
  land <- terra::rast(system.file("extdata", "landscape.tif", package = "multiScaleR"))
  inputs <- kernel_prep(pts = surv_pts, raster_stack = land, max_D = 1700,
                        kernel = kernel, verbose = FALSE)
  dat <- data.frame(landscape_counts, inputs$kernel_dat)
  mod <- glm(counts ~ site + land1 + land2, family = poisson(), data = dat)
  list(inputs = inputs, mod = mod)
}

test_that("a fixed-kernel single start that cannot move warns and is recorded", {
  skip_on_cran()
  ex <- running_example("fixed")
  # Since 0.7.42 a fixed kernel screens by default, so request the single
  # start explicitly to exercise the unscreened stall.
  expect_warning(
    fit <- multiScale_optim(ex$mod, ex$inputs, n_cores = 1, verbose = FALSE,
                            start_strategy = "single"),
    "hard radius.*start_strategy = \"screen\""
  )
  stall <- diagnostics(fit)$start_stall
  expect_true(stall$triggered)
  expect_identical(stall$reason, "hard_radius")
  expect_false(stall$screened)
  expect_equal(stall$function_evaluations, 1L)
  # The reported radii are the starting values.
  expect_equal(fit$scale_est$Mean, unname(stall$start))

  # summary() and print() repeat the explanation.
  expect_output(print(summary(fit)), "hard radius")
  expect_output(print(fit), "hard radius")
})

test_that("a screened fixed-kernel start that cannot move is described as screened", {
  skip_on_cran()
  ex <- running_example("fixed")
  set.seed(1)
  fit <- withCallingHandlers(
    multiScale_optim(ex$mod, ex$inputs, n_cores = 1, verbose = FALSE,
                     start_strategy = "screen"),
    warning = function(w) {
      expect_match(conditionMessage(w), "screened start")
      invokeRestart("muffleWarning")
    })
  stall <- diagnostics(fit)$start_stall
  # The screened start improves on the default start, then stays put.
  expect_identical(stall$reason, "hard_radius")
  expect_true(stall$screened)
  expect_equal(fit$scale_est$Mean, unname(stall$start))
})

test_that("a fixed kernel screens starting values by default", {
  skip_on_cran()
  ex <- running_example("fixed")
  set.seed(1)
  screened <- suppressWarnings(
    multiScale_optim(ex$mod, ex$inputs, n_cores = 1, verbose = FALSE))
  set.seed(1)
  explicit <- suppressWarnings(
    multiScale_optim(ex$mod, ex$inputs, n_cores = 1, verbose = FALSE,
                     start_strategy = "screen"))
  single <- suppressWarnings(
    multiScale_optim(ex$mod, ex$inputs, n_cores = 1, verbose = FALSE,
                     start_strategy = "single"))
  # The default equals an explicit screen and fits better than one start.
  expect_true(diagnostics(screened)$start_stall$screened)
  expect_equal(screened$scale_est, explicit$scale_est)
  expect_gt(as.numeric(logLik(screened$opt_mod)),
            as.numeric(logLik(single$opt_mod)))
})

test_that("smooth kernels start from a coarse grid by default", {
  skip_on_cran()
  ex <- running_example("gaussian")
  fit <- multiScale_optim(ex$mod, ex$inputs, n_cores = 1, verbose = FALSE)
  single <- multiScale_optim(ex$mod, ex$inputs, n_cores = 1, verbose = FALSE,
                             start_strategy = "single")
  expect_null(diagnostics(fit)$start_stall)
  grid <- diagnostics(fit)$start_grid
  expect_identical(grid$method, "grid")
  expect_equal(grid$points, 25L)
  expect_equal(nrow(grid$grid), 25L)
  expect_null(diagnostics(single)$start_grid)
  # On this surface both starts reach the same optimum, and the standard
  # errors come from the same Hessian.
  expect_equal(fit$scale_est$Mean, single$scale_est$Mean, tolerance = 1e-4)
  expect_equal(fit$scale_est$SE, single$scale_est$SE, tolerance = 1e-3)
  expect_equal(as.numeric(logLik(fit$opt_mod)),
               as.numeric(logLik(single$opt_mod)), tolerance = 1e-6)
  # "single" keeps the earlier search exactly.
  par0 <- rep(seq((ex$inputs$min_D / ex$inputs$unit_conv) * 5, 0.8,
                  length = 5)[2], 2)
  earlier <- optim(par0, kernel_scale_fn, hessian = TRUE,
                   lower = rep(ex$inputs$min_D / ex$inputs$unit_conv, 2),
                   upper = rep(1, 2), method = "L-BFGS-B", fitted_mod = ex$mod,
                   d_list = ex$inputs$d_list, cov_df = ex$inputs$raw_cov,
                   control = list(maxit = 1000), kernel = "gaussian",
                   join_by = NULL, opt_context = single$opt_context)
  expect_identical(single$optim_results$par, earlier$par)
  expect_identical(single$optim_results$hessian, earlier$hessian)
})

test_that("a start where every refit fails warns with the refit remedy", {
  skip_on_cran()
  ex <- running_example("gaussian")
  # Stand-in for a glmmTMB model with a non-positive-definite Hessian, whose
  # log-likelihood is NA: logLik.glm() returns NA when the AIC is missing.
  no_loglik <- function(model, data, context) {
    m <- stats::update(model, data = data)
    m$aic <- NA_real_
    m
  }
  expect_warning(
    fit <- multiScale_optim(ex$mod, ex$inputs, n_cores = 1, verbose = FALSE,
                            refit_fn = no_loglik),
    "no refitted model gave a finite log-likelihood.*explicit `start` values"
  )
  stall <- diagnostics(fit)$start_stall
  expect_identical(stall$reason, "refit_failed")
  expect_equal(fit$scale_est$Mean, unname(stall$start))
})

test_that("fits that move from their start are unchanged and not flagged", {
  skip_on_cran()
  ex <- running_example("gaussian")
  expect_no_warning(
    fit <- multiScale_optim(ex$mod, ex$inputs, n_cores = 1, verbose = FALSE)
  )
  expect_null(diagnostics(fit)$start_stall)
  expect_gt(fit$optim_results$counts[[1L]], 1L)
  expect_output(print(summary(fit)), "Optimized Scale of Effect|Fitted Model")
})

test_that("a user start on a bound is not flagged as a stall", {
  # A zero projected gradient at a bound is a legitimate stop.
  diag <- multiScaleR:::.msr_start_stall_diagnostic(
    opt_results = list(par = c(0.5, 0.01), value = 10, counts = c(`function` = 1L, gradient = 1L)),
    start = c(0.5, 0.01), lower = c(0.01, 0.01), upper = c(1, 1),
    unit_conv = 1000, covariates = c("a", "b"), hard_only = TRUE, screened = FALSE)
  expect_null(diag)
  moved <- multiScaleR:::.msr_start_stall_diagnostic(
    opt_results = list(par = c(0.5, 0.4), value = 10, counts = c(`function` = 1L, gradient = 1L)),
    start = c(0.5, 0.3), lower = c(0.01, 0.01), upper = c(1, 1),
    unit_conv = 1000, covariates = c("a", "b"), hard_only = TRUE, screened = FALSE)
  expect_null(moved)
})

test_that("a default start returned after a failed line search is flagged", {
  # Seen with an irregular refit objective: three evaluations, no step taken.
  stalled <- list(par = c(0.244), value = 524,
                  counts = c(`function` = 3L, gradient = 3L))
  diag <- multiScaleR:::.msr_start_stall_diagnostic(
    opt_results = stalled, start = 0.244, lower = 0.01, upper = 1,
    unit_conv = 1700, covariates = "land1", hard_only = FALSE,
    screened = FALSE, default_start = TRUE)
  expect_identical(diag$reason, "no_progress")
  expect_equal(unname(diag$start), 0.244 * 1700)
  expect_match(diag$message, "found no improvement")

  # A user-supplied or screened start may already be an optimum.
  expect_null(multiScaleR:::.msr_start_stall_diagnostic(
    opt_results = stalled, start = 0.244, lower = 0.01, upper = 1,
    unit_conv = 1700, covariates = "land1", hard_only = FALSE,
    screened = FALSE, default_start = FALSE))
})

# Refits that fail next to a supplied start freeze L-BFGS-B: one failed
# finite-difference neighbor returns the penalty, the gradient becomes huge,
# and the line search gives up after about 20 trials with code 52, returning
# the start exactly. The Hessian at the start then includes a failed refit.
stall_args <- function(opt_results, ...) {
  c(list(opt_results = opt_results, start = c(0.22, 0.06), lower = c(0.03, 0.03),
         upper = c(1, 1), unit_conv = 3000, covariates = c("a", "b"),
         hard_only = FALSE, screened = FALSE), list(...))
}
frozen_search <- list(par = c(0.22, 0.06), value = 169.9, convergence = 52L,
                      counts = c(`function` = 21L, gradient = 21L),
                      message = "ERROR: ABNORMAL_TERMINATION_IN_LNSRCH")

test_that("a supplied start returned next to failed refits is flagged", {
  stall <- multiScaleR:::.msr_start_stall_diagnostic
  diag <- do.call(stall, stall_args(frozen_search, default_start = FALSE,
    curvature_status = "hessian_includes_failed_refit"))
  expect_true(diag$triggered)
  expect_identical(diag$reason, "refit_failed_near_start")
  expect_match(diag$message, "not estimates")
  expect_equal(unname(diag$start), c(660, 180))

  # The default start gets the same reason, not "no_progress".
  diag <- do.call(stall, stall_args(frozen_search, default_start = TRUE,
    curvature_status = "hessian_includes_failed_refit"))
  expect_identical(diag$reason, "refit_failed_near_start")

  # A failed search with no usable curvature at the start is flagged too.
  diag <- do.call(stall, stall_args(frozen_search, default_start = FALSE,
    curvature_status = "invalid_hessian"))
  expect_identical(diag$reason, "no_progress")

  # A start whose own refit failed keeps its reason.
  failed <- utils::modifyList(frozen_search, list(value = 1e6^10))
  diag <- do.call(stall, stall_args(failed, default_start = FALSE,
    curvature_status = "hessian_includes_failed_refit"))
  expect_identical(diag$reason, "refit_failed")
})

test_that("a supplied start that is already the optimum stays unflagged", {
  stall <- multiScaleR:::.msr_start_stall_diagnostic
  optimal <- list(par = c(0.22, 0.06), value = 100, convergence = 0L,
                  counts = c(`function` = 3L, gradient = 3L))
  expect_null(do.call(stall, stall_args(optimal, default_start = FALSE,
    curvature_status = "available")))
  # A noisy objective can stop a line search at a true optimum.
  expect_null(do.call(stall, stall_args(frozen_search, default_start = FALSE,
    curvature_status = "available")))
  # A search that moved is never flagged.
  moved <- utils::modifyList(frozen_search, list(par = c(0.25, 0.06)))
  expect_null(do.call(stall, stall_args(moved, default_start = FALSE,
    curvature_status = "hessian_includes_failed_refit")))
})

test_that("multiScale_optim() reports a supplied start frozen by failed refits", {
  skip_on_cran()
  ex <- running_example("gaussian")
  p0 <- c(0.3, 0.3)
  # Refits fail whenever the first sigma exceeds its start, as when a glmmTMB
  # refit on one side of the start has a non-positive-definite Hessian.
  orig <- multiScaleR:::kernel_scale_fn
  local_mocked_bindings(
    kernel_scale_fn = function(par, ..., mod_return = NULL) {
      if (is.null(mod_return) && par[1] > p0[1]) return(1e6^10)
      orig(par, ..., mod_return = mod_return)
    },
    .package = "multiScaleR")
  warnings <- character()
  fit <- withCallingHandlers(
    multiScale_optim(ex$mod, ex$inputs, par = p0, n_cores = 1, verbose = FALSE),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_identical(fit$optim_results$convergence, 52L)
  expect_identical(as.numeric(fit$optim_results$par), p0)
  stall <- diagnostics(fit)$start_stall
  expect_identical(stall$reason, "refit_failed_near_start")
  expect_true(any(grepl("Model refits next to them", warnings)))
  expect_false(any(grepl("estimates stand", warnings)))
  expect_true("start_stall" %in% fit$next_run$flags)
  expect_match(fit$next_run$action, "do not reuse them")
  expect_output(print(fit), "Model refits next to them")
})
