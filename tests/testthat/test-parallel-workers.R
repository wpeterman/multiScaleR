# Skipped on CRAN to keep the package check within CRAN's time limit. CI sets
# NOT_CRAN and runs this file.
skip_on_cran()

# Parallel refit searches send each worker one slim payload, give
# optimParallel() a thin namespace-level objective, and check every worker
# before searching (see "Parallel refit searches" in R/parallel_helpers.R).
# Parallel profile_sigma() runs and raster predictions do the same (see
# "Parallel profiles" and "Parallel raster predictions" there).

# Remove a payload, and anything built from it, stored in this session by a
# test that stands in for a worker.
clear_worker_payload <- function() {
  rm(list = ls(.msr_worker_state, all.names = TRUE), envir = .msr_worker_state)
}

# The fixture model is fitted inside a helper closure, and under load_all()
# its environment chain reaches the attached package environment, so
# serializing it warns that 'package:multiScaleR' may not be available when
# loading. A model fitted at top level or inside an ordinary function does
# not carry that chain. Muffle only that warning; the other PSOCK tests wrap
# whole fits in suppressWarnings().
muffle_fixture_serialization <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("may not be available when loading", conditionMessage(w),
              fixed = TRUE))
      invokeRestart("muffleWarning")
  })
}

test_that("the worker payload holds only the fields the objective reads", {
  fix <- make_core_fixture()
  ki <- fix$kernel_inputs
  ctx <- fix$opt$opt_context
  payload <- .msr_worker_payload(ki, join_by = NULL, opt_context = ctx)

  expect_named(payload, c("d_list", "cov_df", "kernel", "join_by", "opt_context"))
  expect_identical(payload$d_list, ki$d_list)
  expect_identical(payload$cov_df, ki$raw_cov)
  expect_identical(payload$kernel, ki$kernel)
  # The model travels once, inside the context.
  expect_identical(payload$opt_context$fitted_mod, ctx$fitted_mod)

  # Payload check: smaller than the argument sets it replaces, which also
  # carried the model separately and, for screening, the whole preparation
  # object.
  size <- function(x) muffle_fixture_serialization(length(serialize(x, NULL)))
  old_search <- list(fitted_mod = fix$fitted_mod, d_list = ki$d_list,
                     cov_df = ki$raw_cov, kernel = ki$kernel, join_by = NULL,
                     opt_context = ctx)
  old_screen <- list(fitted_mod = fix$fitted_mod, kernel_inputs = ki,
                     join_by = NULL, opt_context = ctx)
  expect_lt(size(payload), size(old_search))
  expect_lt(size(payload), size(old_screen))

  # Lean inputs have no cell-level data to send.
  lean <- ki
  lean$d_list <- lean$raw_cov <- NULL
  lean_payload <- .msr_worker_payload(lean, NULL, ctx)
  expect_null(lean_payload$d_list)
  expect_null(lean_payload$cov_df)
})

test_that("worker-side functions reproduce kernel_scale_fn() from the stored payload", {
  fix <- make_core_fixture()
  ki <- fix$kernel_inputs
  ctx <- fix$opt$opt_context
  par <- 40 / ki$unit_conv
  expected <- kernel_scale_fn(par = par, d_list = ki$d_list, cov_df = ki$raw_cov,
                              kernel = ki$kernel, fitted_mod = fix$fitted_mod,
                              opt_context = ctx)

  clear_worker_payload()
  expect_error(.msr_get_worker_payload(), "has not received the optimization data")
  probe <- .msr_worker_probe(par)
  expect_true(is.na(probe$value))
  expect_match(probe$error, "has not received the optimization data")

  # Stand in for one worker by storing the payload in this session.
  on.exit(clear_worker_payload(), add = TRUE)
  .msr_set_worker_payload(.msr_worker_payload(ki, NULL, ctx))
  expect_identical(.msr_worker_objective(par), expected)
  probe <- .msr_worker_probe(par)
  expect_identical(probe$value, as.numeric(expected))
  expect_true(is.na(probe$error))

  screened <- .msr_worker_screen(par, lwr = ki$min_D / ki$unit_conv,
                                 uppr = ki$max_D / ki$unit_conv, screen_maxit = 2)
  direct <- .msr_screen_run(par, lwr = ki$min_D / ki$unit_conv,
                            uppr = ki$max_D / ki$unit_conv, fitted_mod = NULL,
                            kernel_inputs = ki, join_by = NULL,
                            opt_context = ctx, screen_maxit = 2)
  expect_identical(screened$par, direct$par)
  expect_identical(screened$value, direct$value)
})

test_that("the worker probe check stops on failed or disagreeing workers", {
  ok <- function(value) list(value = value, error = NA_character_)
  failed <- function(message) list(value = NA_real_, error = message)
  penalty <- 1e6^10

  expect_identical(.msr_check_worker_probe(list(ok(12.5), ok(12.5)), 12.5),
                   c(12.5, 12.5))
  # Differences below the relative tolerance pass.
  expect_silent(.msr_check_worker_probe(list(ok(12.5 + 1e-9)), 12.5))

  lookup <- paste0("Failed to refit the model with the optimized covariates. ",
                   "Original error: object 'fam' not found",
                   .msr_lookup_error_hint())
  err <- tryCatch(.msr_check_worker_probe(list(ok(12.5), failed(lookup)), 12.5),
                  error = identity)
  expect_s3_class(err, "error")
  msg <- conditionMessage(err)
  for (phrase in c("although the main R session could", "Worker 2 reported",
                   "object 'fam' not found",
                   "names an object that multiScaleR cannot find",
                   "n_cores = 1")) {
    expect_match(msg, phrase, fixed = TRUE)
  }
  expect_null(conditionCall(err))

  # A worker that returns the failure value without an error.
  expect_error(.msr_check_worker_probe(list(ok(penalty)), 12.5),
               "Worker 1 found no finite log-likelihood.*names an object that multiScaleR cannot find")
  expect_error(.msr_check_worker_probe(list(ok(NaN)), 12.5),
               "no finite log-likelihood")
  expect_error(.msr_check_worker_probe(list("not a probe result"), 12.5),
               "returned no probe result")
  # A finite value that differs from the main session's.
  expect_error(.msr_check_worker_probe(list(ok(12.5), ok(14)), 12.5),
               "do not reproduce the main R session's log-likelihood.*worker 2")

  # When the main session itself failed at the probed scales, workers that
  # fail the same way pass, but worker errors still stop.
  expect_identical(.msr_check_worker_probe(list(ok(penalty)), penalty), penalty)
  err <- tryCatch(.msr_check_worker_probe(list(failed(lookup)), penalty),
                  error = identity)
  expect_s3_class(err, "error")
  expect_false(grepl("although the main R session could", conditionMessage(err)))

  # profile_sigma() probes at the estimate and names its own remedy.
  err <- tryCatch(.msr_check_worker_probe(list(failed(lookup)), 12.5,
                                          at = "the estimated scales",
                                          task = "profile"),
                  error = identity)
  for (phrase in c("at the estimated scales, although the main R session could",
                   "Use `n_cores = 1` to profile in the main R session instead.")) {
    expect_match(conditionMessage(err), phrase, fixed = TRUE)
  }
  expect_error(.msr_check_worker_probe(list(ok(14)), 12.5, at = "the estimated scales"),
               "log-likelihood at the estimated scales")
})

test_that("parallel searches give optimParallel() a thin objective and no data", {
  fix <- make_core_fixture()
  captured <- new.env(parent = emptyenv())

  out <- with_mocked_bindings(
    multiScale_optim(
      fitted_mod = fix$fitted_mod,
      kernel_inputs = fix$kernel_inputs,
      par = 0.2,
      n_cores = 2,
      verbose = FALSE
    ),
    makeCluster = function(...) "cl",
    setDefaultCluster = function(cl = NULL) invisible(NULL),
    cluster_prep = function(model, cl) "stats",
    .msr_prepare_workers = function(cl, payload, probe_par, probe_value = NULL) {
      captured$payload <- payload
      captured$probe_par <- probe_par
      captured$probe_value <- probe_value
      invisible(NULL)
    },
    optimParallel = function(par, fn, ...) {
      captured$fn <- fn
      captured$dots <- names(list(...))
      captured$dots_bytes <- length(serialize(list(...), NULL))
      list(par = par, value = 1, counts = c(`function` = 5L, gradient = 5L),
           convergence = 0L, hessian = matrix(1, 1, 1))
    },
    stopCluster = function(cl) invisible(NULL),
    .package = "multiScaleR"
  )

  expect_s3_class(out, "multiScaleR")
  expect_identical(captured$fn, .msr_worker_objective)
  # Only optimParallel()'s own settings pass through, never the model or data.
  expect_setequal(captured$dots, c("hessian", "lower", "upper", "control", "parallel"))
  expect_lt(captured$dots_bytes, 5000)
  expect_named(captured$payload, c("d_list", "cov_df", "kernel", "join_by", "opt_context"))
  expect_identical(captured$payload$opt_context$fitted_mod, fix$fitted_mod)
  # Workers are checked at the main-session probe's parameters and value.
  expect_equal(captured$probe_par, 0.2)
  expect_equal(
    captured$probe_value,
    kernel_scale_fn(par = 0.2, d_list = fix$kernel_inputs$d_list,
                    cov_df = fix$kernel_inputs$raw_cov,
                    kernel = fix$kernel_inputs$kernel,
                    fitted_mod = fix$fitted_mod,
                    opt_context = captured$payload$opt_context)
  )
})

test_that("parallel screening sends the payload once and small tasks", {
  fix <- make_core_fixture()
  captured <- new.env(parent = emptyenv())
  captured$task_bytes <- numeric()
  on.exit(clear_worker_payload(), add = TRUE)

  set.seed(20261129)
  start <- with_mocked_bindings(
    .msr_prescreen_start(
      par = c(0.2),
      n_covs = 1,
      lwr = c(0.05),
      uppr = c(0.8),
      fitted_mod = fix$fitted_mod,
      kernel_inputs = fix$kernel_inputs,
      join_by = NULL,
      opt_context = fix$opt$opt_context,
      screen_n_sigma = 3,
      screen_n_jitter = 2,
      screen_maxit = 2,
      screen_jitter_sd = 0.5,
      n_cores = 2,
      PSOCK = TRUE,
      verbose = FALSE,
      probe_value = 17
    ),
    makeCluster = function(n) structure(list(n = n), class = "cluster"),
    cluster_prep = function(model, cl) invisible(NULL),
    .msr_prepare_workers = function(cl, payload, probe_par, probe_value = NULL) {
      captured$payload <- payload
      captured$probe_par <- probe_par
      captured$probe_value <- probe_value
      # Stand in for the workers by keeping the payload in this session.
      .msr_set_worker_payload(payload)
      invisible(NULL)
    },
    parLapply = function(cl, X, fun, ...) {
      captured$fun <- fun
      captured$args <- names(list(...))
      # The data in one task. The function itself is a namespace reference,
      # except under load_all(keep.source = TRUE), where it carries its source.
      captured$task_bytes <- length(serialize(list(X[[1]], ...), NULL))
      lapply(X, fun, ...)
    },
    stopCluster = function(cl) invisible(NULL),
    .package = "multiScaleR"
  )

  expect_type(start, "double")
  expect_identical(captured$fun, .msr_worker_screen)
  expect_setequal(captured$args, c("lwr", "uppr", "screen_maxit"))
  expect_lt(captured$task_bytes, 5000)
  expect_named(captured$payload, c("d_list", "cov_df", "kernel", "join_by", "opt_context"))
  # The probe uses the start the prescreen received and the main value.
  expect_equal(captured$probe_par, 0.2)
  expect_identical(captured$probe_value, 17)
})

test_that("PSOCK workers pass the probe and keep the payload for the search", {
  skip_on_cran()
  skip_on_covr() # See the PSOCK tests in test-optimization-workflow.R.
  skip_if_not_installed("pkgload")

  fix <- make_core_fixture()
  ki <- fix$kernel_inputs
  ctx <- fix$opt$opt_context
  par <- 40 / ki$unit_conv
  main_value <- kernel_scale_fn(par = par, d_list = ki$d_list, cov_df = ki$raw_cov,
                                kernel = ki$kernel, fitted_mod = NULL,
                                opt_context = ctx)

  cl <- parallel::makeCluster(2)
  on.exit(.msr_stop_cluster(cl), add = TRUE)
  cluster_prep(fix$fitted_mod, cl)

  values <- muffle_fixture_serialization(
    .msr_prepare_workers(cl, .msr_worker_payload(ki, NULL, ctx),
                         probe_par = par)
  )
  expect_equal(values, rep(main_value, 2))
  on_workers <- parallel::clusterCall(cl, .msr_worker_objective, par)
  expect_equal(unlist(on_workers), rep(main_value, 2))
})

test_that("PSOCK fits stop when the model call names a session-only object", {
  skip_on_cran()
  skip_on_covr() # See the PSOCK tests in test-optimization-workflow.R.
  skip_if_not_installed("pkgload")

  fix <- make_core_fixture()
  # Fit as a top-level script would: the formula's environment is the global
  # environment, and the call names a family object that exists only there.
  # PSOCK workers start with an empty global environment.
  assign(".msr_test_session_family", stats::poisson(), envir = globalenv())
  assign(".msr_test_session_data", fix$df, envir = globalenv())
  on.exit(rm(list = c(".msr_test_session_family", ".msr_test_session_data"),
             envir = globalenv()), add = TRUE)
  session_mod <- eval(quote(glm(y ~ cont1 + site,
                                family = .msr_test_session_family,
                                data = .msr_test_session_data)),
                      envir = globalenv())
  par <- 40 / fix$kernel_inputs$unit_conv

  # The main session can refit the model, so a serial search works.
  serial <- suppressWarnings(multiScale_optim(session_mod, fix$kernel_inputs,
                                              par = par, verbose = FALSE))
  expect_true(all(is.finite(serial$scale_est$Mean)))

  # Before the probe, every worker refit returned the failure value, and the
  # search returned its start with a warning that blamed the starting model.
  # The optimizer cluster now stops before searching.
  expect_error(
    multiScale_optim(session_mod, fix$kernel_inputs, par = par, n_cores = 2,
                     PSOCK = TRUE, verbose = FALSE),
    paste0("although the main R session could.*",
           "object '.msr_test_session_family' not found.*",
           "names an object that multiScaleR cannot find")
  )
  # So does the screening cluster, before any screening search.
  set.seed(1)
  expect_error(
    multiScale_optim(session_mod, fix$kernel_inputs, start_strategy = "screen",
                     screen_n_sigma = 3, screen_n_jitter = 1, screen_maxit = 1,
                     n_cores = 2, PSOCK = TRUE, verbose = FALSE),
    "names an object that multiScaleR cannot find"
  )
})


# Parallel profile_sigma() ------------------------------------------------------

# A two-covariate fit on the refit backend, so a slice has one task per
# covariate. Kept with its inputs, so a test can refit the same data with a
# model whose call names objects in the global environment.
make_two_covariate_fit <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    sf <- make_simulation_fixture()
    ki <- kernel_prep(pts = sf$sim$pts, raster_stack = sf$rs_two, max_D = 250,
                      kernel = "gaussian", verbose = FALSE)
    df <- data.frame(y = sf$sim$df$y, ki$kernel_dat)
    mod <- glm(y ~ bin1 + cont1, family = poisson(), data = df)
    fit <- suppressWarnings(multiScale_optim(mod, ki, verbose = FALSE))
    cache <<- list(kernel_inputs = ki, df = df, fit = fit)
    cache
  }
})

test_that("the profile payload carries the fit's data once", {
  fit <- make_two_covariate_fit()$fit
  settings <- list(method = "slice", sigma_seq = c(30, 60, 120), n = 15, k_total = 5)
  payload <- .msr_profile_worker_payload(fit, settings)

  # The refit data travel once, at the top level, as for a search.
  expect_named(payload, c("d_list", "cov_df", "kernel", "join_by", "opt_context",
                          "fit", "settings"))
  expect_identical(payload$d_list, fit$kernel_inputs$d_list)
  expect_identical(payload$cov_df, fit$kernel_inputs$raw_cov)
  expect_identical(payload$opt_context, fit$opt_context)
  expect_identical(payload$settings, settings)
  # The fitted object travels without them, without the model, and without
  # the kernel data and the second copy of the binned summaries.
  expect_s3_class(payload$fit, "multiScaleR")
  expect_named(payload$fit$kernel_inputs, c("kernel", "unit_conv", "scale_vars"))
  expect_false(any(c("opt_context", "opt_mod", "join_by") %in% names(payload$fit)))
  expect_identical(payload$fit$scale_est, fit$scale_est)
  expect_identical(payload$fit$optim_results, fit$optim_results)

  # Each worker used to unserialize the whole fitted object, and its kernel
  # inputs and context again, inside the frame of a closure.
  size <- function(x) muffle_fixture_serialization(length(serialize(x, NULL)))
  expect_lt(size(payload), size(fit))
})

test_that("worker-side profile functions reproduce the serial profile", {
  fit <- make_two_covariate_fit()$fit
  grid <- c(30, 60, 120)
  on.exit(clear_worker_payload(), add = TRUE)

  # A slice: one task per covariate, standing in for a worker in this session.
  serial <- suppressWarnings(profile_sigma(fit, sigma_values = grid, verbose = FALSE))
  .msr_set_worker_payload(.msr_profile_worker_payload(fit, list(
    method = "slice", sigma_seq = grid, n = .msr_model_nobs(fit$opt_mod),
    k_total = .msr_selection_parameter_count(fit))))
  rows <- do.call(rbind, lapply(1:2, .msr_worker_slice))
  rownames(rows) <- NULL
  expect_identical(rows, serial$profiles)

  # A profile: the zero-effect fit and a warm chain match the main session's
  # point solver. A new payload drops the slice evaluator built above.
  value_hat <- fit$optim_results$value
  cutoff <- value_hat + stats::qchisq(0.95, df = 1) / 2
  solver <- .msr_profile_solver(fit, cutoff)
  settings <- list(method = "profile", sigma_seq = grid,
                   sigma_hat = solver$sigma(solver$par_hat[1:2]), cutoff = cutoff,
                   refine = FALSE, value_hat = value_hat)
  .msr_set_worker_payload(.msr_profile_worker_payload(fit, settings))
  expect_null(get0("profile", envir = .msr_worker_state, inherits = FALSE))
  zero <- .msr_worker_profile_zero(1L)
  expect_identical(zero, solver$zero(1L))
  task <- list(j = 1L, side = "upper", zero = zero)
  coord <- function(s) s / fit$kernel_inputs$unit_conv
  expect_identical(.msr_worker_profile_chain(task),
                   .msr_profile_chain(task, settings, coord, solver = solver))
})

test_that("parallel profiles send the payload once and tasks without data", {
  fit <- make_two_covariate_fit()$fit
  grid <- c(30, 60, 120)
  captured <- new.env(parent = emptyenv())
  on.exit(clear_worker_payload(), add = TRUE)
  local_mocked_bindings(
    makeCluster = function(n) structure(list(n = n), class = "cluster"),
    cluster_prep = function(model, cl) invisible(NULL),
    .msr_prepare_workers = function(cl, payload, probe_par, probe_value = NULL, ...) {
      captured$payload <- payload
      captured$probe_par <- probe_par
      captured$wording <- list(...)
      # Stand in for the workers by keeping the payload in this session.
      .msr_set_worker_payload(payload)
      invisible(NULL)
    },
    parLapply = function(cl, X, fun, ...) {
      captured$funs <- c(captured$funs, list(fun))
      # The data in the largest task. The function is a namespace reference,
      # except under load_all(keep.source = TRUE), where it carries its source.
      captured$task_bytes <- c(captured$task_bytes,
        max(vapply(X, function(task) length(serialize(task, NULL)), numeric(1))))
      lapply(X, fun, ...)
    },
    .msr_stop_cluster = function(cl) invisible(NULL),
    .package = "multiScaleR"
  )

  # A slice: one covariate index per task.
  slice <- suppressWarnings(profile_sigma(fit, sigma_values = grid, n_cores = 4,
                                          verbose = FALSE))
  expect_identical(captured$funs, list(.msr_worker_slice))
  expect_lt(max(captured$task_bytes), 5000)
  expect_identical(captured$payload$settings$method, "slice")
  expect_identical(captured$probe_par, .msr_estimate_par(fit))
  expect_identical(captured$wording, list(at = "the estimated scales", task = "profile"))
  expect_identical(slice$profiles, suppressWarnings(
    profile_sigma(fit, sigma_values = grid, verbose = FALSE))$profiles)

  # A profile: zero-effect fits, then chains that carry only their own
  # covariate's zero-effect fit.
  captured$funs <- captured$task_bytes <- NULL
  prof <- suppressWarnings(profile_sigma(fit, method = "profile", sigma_values = grid,
                                         n_cores = 2, verbose = FALSE))
  expect_identical(captured$funs, list(.msr_worker_profile_zero, .msr_worker_profile_chain))
  expect_lt(max(captured$task_bytes), 5000)
  expect_identical(captured$payload$settings$method, "profile")
  serial <- suppressWarnings(profile_sigma(fit, method = "profile", sigma_values = grid,
                                           verbose = FALSE))
  expect_identical(prof$profiles, serial$profiles)
  expect_identical(prof$ridge, serial$ridge)
  expect_identical(prof$zero_effect, serial$zero_effect)
})

test_that("PSOCK slices match the serial slice", {
  skip_on_cran()
  skip_on_covr() # See the PSOCK tests in test-optimization-workflow.R.
  skip_if_not_installed("pkgload")

  fit <- make_two_covariate_fit()$fit
  grid <- c(30, 60, 120)
  serial <- suppressWarnings(profile_sigma(fit, sigma_values = grid, verbose = FALSE))
  parallel <- suppressWarnings(profile_sigma(fit, sigma_values = grid, n_cores = 2,
                                             verbose = FALSE))
  expect_identical(parallel$profiles, serial$profiles)
})

test_that("PSOCK profiles stop when the model call names a session-only object", {
  skip_on_cran()
  skip_on_covr() # See the PSOCK tests in test-optimization-workflow.R.
  skip_if_not_installed("pkgload")

  two <- make_two_covariate_fit()
  # Fit as a top-level script would: the call names a family object and data
  # that exist only in the global environment, which PSOCK workers lack.
  assign(".msr_test_session_family", stats::poisson(), envir = globalenv())
  assign(".msr_test_session_data", two$df, envir = globalenv())
  on.exit(rm(list = c(".msr_test_session_family", ".msr_test_session_data"),
             envir = globalenv()), add = TRUE)
  session_mod <- eval(quote(glm(y ~ bin1 + cont1, family = .msr_test_session_family,
                                data = .msr_test_session_data)),
                      envir = globalenv())
  session_fit <- suppressWarnings(multiScale_optim(session_mod, two$kernel_inputs,
                                                   verbose = FALSE))
  grid <- c(30, 60, 120)

  # The main session can refit the model, so serial profiles work.
  serial <- suppressWarnings(profile_sigma(session_fit, sigma_values = grid,
                                           verbose = FALSE))
  expect_true(all(is.finite(serial$profiles$LL)))

  # Before the probe, a parallel slice stopped with a refit error from inside
  # a worker, and a parallel profile returned every value but the estimate as
  # "failed", without an error. Both now stop before profiling.
  expect_error(
    profile_sigma(session_fit, sigma_values = grid, n_cores = 2, verbose = FALSE),
    paste0("could not refit the model at the estimated scales, although the main ",
           "R session could.*object '.msr_test_session_family' not found.*",
           "names an object that multiScaleR cannot find.*",
           "Use `n_cores = 1` to profile")
  )
  expect_error(
    profile_sigma(session_fit, method = "profile", sigma_values = grid, n_cores = 2,
                  verbose = FALSE),
    "although the main R session could.*names an object that multiScaleR cannot find"
  )
})


# Parallel raster predictions ---------------------------------------------------

test_that("the raster worker check stops on failed or disagreeing workers", {
  ok <- function(value) list(value = value, error = NA_character_)
  failed <- function(message) list(value = NULL, error = message)

  expect_true(.msr_check_raster_workers(list(ok(c(1, 2)), ok(c(1, 2))), c(1, 2)))
  # Data frames of fits and standard errors compare by value.
  both <- data.frame(fit = c(1, 2), se.fit = c(0.1, 0.2))
  expect_true(.msr_check_raster_workers(list(ok(both)), both))

  err <- tryCatch(.msr_check_raster_workers(
    list(ok(1), failed("could not find function \"f\"")), 1), error = identity)
  expect_s3_class(err, "error")
  for (phrase in c("could not predict from the model, although the main R session could",
                   "Worker 2 reported: could not find function \"f\"",
                   "Keep every model variable in the model's data",
                   "Use `raster_args = list(cores = 1)`")) {
    expect_match(conditionMessage(err), phrase, fixed = TRUE)
  }
  expect_null(conditionCall(err))
  # Other errors get no lookup advice.
  err <- tryCatch(.msr_check_raster_workers(list(failed("singular fit")), 1),
                  error = identity)
  expect_false(grepl("Keep every model variable", conditionMessage(err)))
  expect_error(.msr_check_raster_workers(list("not a probe result"), 1),
               "returned no probe result")
  expect_error(.msr_check_raster_workers(list(ok(c(1, 2)), ok(c(1, 2.5))), c(1, 2)),
               "do not reproduce the main R session's raster predictions \\(worker 2\\)")
})

test_that("PSOCK raster predictions match serial ones and check the workers", {
  skip_on_cran()
  skip_on_covr() # See the PSOCK tests in test-optimization-workflow.R.
  skip_if_not_installed("pkgload")

  f <- refit_spatial_fixture()
  layers_for <- function(object) kernel_scale.raster(f$rasters, multiScaleR = object,
    scale_center = TRUE, include_fixed = TRUE, match_buffer = TRUE, verbose = FALSE,
    site_values = list(group = "b", z = 0.2), offset_values = c(exposure = 2))
  layers <- layers_for(f$object)
  serial <- predict(f$object, layers, se.fit = TRUE, uncertainty = "conditional")
  # Three blocks: the first rows check the workers, and every block is split
  # between them.
  parallel <- muffle_fixture_serialization(
    predict(f$object, layers, se.fit = TRUE, uncertainty = "conditional",
            raster_args = list(cores = 2, wopt = list(steps = 3, progress = 0)))
  )
  expect_equal(terra::values(parallel), terra::values(serial), tolerance = 1e-12)

  # A model whose formula calls a function that exists only in the global
  # environment predicts in the main session, but not on PSOCK workers.
  assign(".msr_test_session_transform", function(v) 2 * v, envir = globalenv())
  assign(".msr_test_session_data", f$data, envir = globalenv())
  on.exit(rm(list = c(".msr_test_session_transform", ".msr_test_session_data"),
             envir = globalenv()), add = TRUE)
  object <- f$object
  object$opt_mod <- eval(quote(glm(y ~ mean + rough + fixed + group +
                                     .msr_test_session_transform(z) +
                                     offset(log(exposure)),
                                   data = .msr_test_session_data,
                                   family = poisson())),
                         envir = globalenv())
  session_layers <- layers_for(object)
  expect_true(any(is.finite(terra::values(predict(object, session_layers)))))
  expect_error(
    predict(object, session_layers, raster_args = list(cores = 2)),
    paste0("could not predict from the model, although the main R session could.*",
           "could not find function \".msr_test_session_transform\".*",
           "raster_args = list\\(cores = 1\\)")
  )
})
