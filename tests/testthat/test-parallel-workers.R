# Parallel refit searches send each worker one slim payload, give
# optimParallel() a thin namespace-level objective, and check every worker
# before searching (see "Parallel refit searches" in R/parallel_helpers.R).

# Remove a payload stored in this session by a test that stands in for a
# worker.
clear_worker_payload <- function() {
  if (exists("payload", envir = .msr_worker_state, inherits = FALSE))
    rm("payload", envir = .msr_worker_state)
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
