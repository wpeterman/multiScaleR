# The refit backend replays the model's fitting call with new data at every
# candidate scale. Names in that call must find the objects they found when
# the model was fitted, not base or stats functions of the same name (found
# in the 2026-11-30 overnight evaluations: `nAGQ = q` became base::q(), and a
# helper's `formula` argument became stats::formula()).

# One small landscape, Poisson counts, and a binary response with 20 sites of
# two points each.
scoping_fixture <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    rs <- sim_rast(dim = 60, resolution = 10, user_seed = 5)
    sim <- sim_dat(alpha = 0.5, beta = 0.5, kernel = "gaussian", sigma = 50,
                   type = "count", n_points = 40, raster_stack = rs[["bin1"]],
                   max_D = 200, user_seed = 6)
    inputs <- kernel_prep(sim$pts, rs[["bin1"]], max_D = 200, verbose = FALSE)
    dat <- data.frame(y = sim$obs, inputs$kernel_dat)
    set.seed(3)
    dat$site <- factor(rep(seq_len(20), each = 2))
    dat$yb <- stats::rbinom(nrow(dat), 1, stats::plogis(
      -0.2 + 0.9 * as.numeric(scale(dat$bin1)) + stats::rnorm(20)[dat$site]))
    cache <<- list(inputs = inputs, dat = dat)
    cache
  }
})

# Bind objects in the global environment, as a user's workspace holds them for
# a model fitted at top level. Returns a function that restores what was
# there before; call it with on.exit().
bind_in_workspace <- function(values) {
  ws <- globalenv()
  had <- vapply(names(values), exists, logical(1), envir = ws, inherits = FALSE)
  old <- mget(names(values)[had], envir = ws)
  list2env(values, envir = ws)
  function() {
    rm(list = names(values)[!had], envir = ws)
    list2env(old, envir = ws)
    invisible(NULL)
  }
}

test_that("a formula passed to a helper's `formula` argument is refitted", {
  f <- scoping_fixture()
  # The stored call names `formula`, which outside the helper is stats::formula().
  helper <- function(formula, dat) stats::glm(formula, family = poisson(), data = dat)
  model <- helper(y ~ bin1, f$dat)
  # R 4.6 stores that name in the call. R-devel (since September 2026) stores
  # the formula itself, so set the name to test the same call on both.
  model$call$formula <- quote(formula)
  fit <- multiScale_optim(model, f$inputs, verbose = FALSE)
  ref <- multiScale_optim(stats::glm(y ~ bin1, family = poisson(), data = f$dat),
                          f$inputs, verbose = FALSE)
  expect_equal(fit$scale_est$Mean, ref$scale_est$Mean, tolerance = 1e-6)
  expect_equal(as.numeric(stats::logLik(fit$opt_mod)),
               as.numeric(stats::logLik(ref$opt_mod)), tolerance = 1e-8)

  # A different formula under that name where the call is replayed (the
  # model's formula environment, here this test) must not replace the
  # model's own formula.
  formula <- y ~ 1
  again <- multiScale_optim(model, f$inputs, verbose = FALSE)
  rm(formula)
  expect_identical(attr(stats::terms(again$opt_mod), "term.labels"), "bin1")
  expect_equal(again$scale_est$Mean, ref$scale_est$Mean, tolerance = 1e-6)

  skip_on_cran()
  skip_if_not_installed("mgcv")
  gam_helper <- function(formula, dat) mgcv::gam(formula, family = poisson(), data = dat)
  gam_fit <- multiScale_optim(gam_helper(y ~ bin1, f$dat), f$inputs, verbose = FALSE)
  expect_equal(gam_fit$scale_est$Mean, ref$scale_est$Mean, tolerance = 1e-4)
})

test_that("a workspace object named like a base function reaches the refit", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  f <- scoping_fixture()
  restore <- bind_in_workspace(list(q = 3L, .msr_scoping_dat = f$dat))
  on.exit(restore(), add = TRUE)
  # Fitted at top level, as in a script: the formula's environment is the
  # workspace, where `q` is the user's 3, not base::q().
  model <- eval(quote(lme4::glmer(yb ~ bin1 + (1 | site), family = binomial,
                                  data = .msr_scoping_dat, nAGQ = q)), globalenv())
  expect_identical(environment(stats::formula(model)), globalenv())
  fit <- multiScale_optim(model, f$inputs, verbose = FALSE)
  expect_equal(unname(fit$opt_mod@devcomp$dims[["nAGQ"]]), 3)
  ref <- multiScale_optim(lme4::glmer(yb ~ bin1 + (1 | site), family = binomial,
                                      data = f$dat, nAGQ = 3L),
                          f$inputs, verbose = FALSE)
  expect_equal(fit$scale_est$Mean, ref$scale_est$Mean, tolerance = 1e-6)
})

test_that("a workspace `gamma` reaches a gam refit", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  f <- scoping_fixture()
  restore <- bind_in_workspace(list(gamma = 1.4, .msr_scoping_dat = f$dat))
  on.exit(restore(), add = TRUE)
  model <- eval(quote(mgcv::gam(y ~ bin1, family = poisson(), data = .msr_scoping_dat,
                                gamma = gamma)), globalenv())
  fit <- multiScale_optim(model, f$inputs, verbose = FALSE)
  ref <- multiScale_optim(mgcv::gam(y ~ bin1, family = poisson(), data = f$dat, gamma = 1.4),
                          f$inputs, verbose = FALSE)
  expect_equal(fit$scale_est$Mean, ref$scale_est$Mean, tolerance = 1e-6)
})

test_that("a workspace data frame named `data` never replaces the refit data", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  f <- scoping_fixture()
  restore <- bind_in_workspace(list(data = f$dat))
  on.exit(restore(), add = TRUE)
  # lme4's update() evaluates the call in the formula environment first, where
  # `data` is this data frame; every refit then used the original covariates.
  model <- eval(quote(lme4::glmer(yb ~ bin1 + (1 | site), family = binomial,
                                  data = data)), globalenv())
  fit <- multiScale_optim(model, f$inputs, verbose = FALSE)
  ref <- multiScale_optim(lme4::glmer(yb ~ bin1 + (1 | site), family = binomial,
                                      data = f$dat),
                          f$inputs, verbose = FALSE)
  expect_equal(fit$scale_est$Mean, ref$scale_est$Mean, tolerance = 1e-6)
  expect_false(isTRUE(all.equal(fit$opt_mod@frame$bin1, f$dat$bin1)))
})

test_that("shared-coefficient offset models replay calls where they were fitted", {
  skip_on_cran()
  # multiScale_joint() refits each model with its shared covariate as an
  # offset. That refit replayed the call from inside multiScaleR, where a
  # model fitted inside a function could not find its local `fam`.
  rs <- sim_rast(dim = 60, resolution = 10, user_seed = 5)
  make_set <- function(seed) {
    sim <- sim_dat(alpha = 0.5, beta = 0.5, kernel = "gaussian", sigma = 50,
                   type = "count", n_points = 40, raster_stack = rs[["bin1"]],
                   max_D = 200, user_seed = seed)
    inputs <- kernel_prep(sim$pts, rs[["bin1"]], max_D = 200, verbose = FALSE)
    list(inputs = inputs, dat = data.frame(y = sim$obs, inputs$kernel_dat))
  }
  sets <- list(a = make_set(6), b = make_set(7))
  local_fit <- function(x) {
    fam <- poisson()
    multiScale_optim(stats::glm(y ~ bin1, family = fam, data = x$dat), x$inputs,
                     verbose = FALSE)
  }
  plain_fit <- function(x)
    multiScale_optim(stats::glm(y ~ bin1, family = poisson(), data = x$dat), x$inputs,
                     verbose = FALSE)
  joint <- suppressWarnings(multiScale_joint(lapply(sets, local_fit), scales = "common",
                                             share = "bin1", profile = FALSE,
                                             verbose = FALSE))
  ref <- suppressWarnings(multiScale_joint(lapply(sets, plain_fit), scales = "common",
                                           share = "bin1", profile = FALSE,
                                           verbose = FALSE))
  expect_equal(joint$logLik, ref$logLik, tolerance = 1e-8)
  expect_equal(coef(joint), coef(ref), tolerance = 1e-6)
})

test_that("a name that finds only a function stops before the search with a hint", {
  skip_if_not_installed("lme4")
  f <- scoping_fixture()
  # The helper's `q` is gone once it returns, so the replayed call can find
  # only base::q(). No refit can succeed, and the search must not start.
  helper <- function(fo, dat, q) lme4::glmer(fo, family = binomial, data = dat, nAGQ = q)
  model <- helper(yb ~ bin1 + (1 | site), f$dat, 3L)
  expect_error(multiScale_optim(model, f$inputs, verbose = FALSE),
               "atomic and list types.*finds only as a function of the same name")

  expect_true(.msr_lookup_error("object of type 'closure' is not subsettable"))
  expect_true(.msr_lookup_error("comparison (>) is possible only for atomic and list types"))
  expect_false(.msr_lookup_error("NA/NaN/Inf in 'y'"))
})
