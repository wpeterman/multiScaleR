# Tests for the experimental kernel_shape_check() (lit-scan item 1).
#
# Fixtures: a Gaussian truth (sigma 60 m) on a 1 km simulated raster with
# Poisson counts, fitted with the refit backend. Fits are cached by key so
# each fit runs once per file. The heavier fixtures are used only in tests
# that skip on CRAN.

ksc_fixture <- local({
  cache <- list()
  function(kernel = "gaussian", store_cell_data = TRUE) {
    key <- paste(kernel, store_cell_data, sep = "_")
    if (!is.null(cache[[key]])) return(cache[[key]])
    rs <- sim_rast(dim = 100, resolution = 10, user_seed = 3)
    sim <- sim_dat(alpha = 1, beta = 0.6, kernel = "gaussian", type = "count",
                   n_points = 150, raster_stack = rs$cont1, sigma = 60,
                   max_D = 250, user_seed = 1)
    ki <- kernel_prep(pts = sim$pts, raster_stack = rs$cont1, max_D = 250,
                      kernel = kernel, verbose = FALSE,
                      store_cell_data = store_cell_data)
    dat <- data.frame(y = sim$obs, ki$kernel_dat)
    m <- glm(y ~ cont1, family = poisson, data = dat)
    fit <- multiScale_optim(m, ki, verbose = FALSE)
    cache[[key]] <<- list(fit = fit, sim = sim, ki = ki, rs = rs)
    cache[[key]]
  }
})

test_that("kernel_shape_check() returns the documented curve and tests", {
  skip_if_not_installed("mgcv")
  fit <- ksc_fixture()$fit
  ks <- kernel_shape_check(fit, "cont1")

  expect_s3_class(ks, "msr_kernel_shape_check")
  expect_identical(ks$covariate, "cont1")
  expect_identical(ks$kernel, "gaussian")
  expect_equal(ks$sigma, fit$scale_est["cont1", "Mean"])
  expect_true(is.na(ks$shape))
  expect_named(ks$curve, c("distance", "ring_weight", "lower", "upper",
                           "kernel_weight", "cells"))
  expect_equal(nrow(ks$curve), 32L)
  expect_true(all(diff(ks$curve$distance) > 0))
  expect_true(all(ks$curve$cells > 0))
  expect_true(all(ks$curve$lower <= ks$curve$ring_weight + 1e-12))
  expect_true(all(ks$curve$ring_weight <= ks$curve$upper + 1e-12))
  expect_identical(ks$tests$test, c("augmented LRT", "AIC(kernel) - AIC(lag)"))
  expect_true(is.finite(ks$tests$statistic[1]) && ks$tests$statistic[1] >= 0)
  expect_equal(ks$tests$df[1], 5)
  expect_true(ks$tests$p_value[1] >= 0 && ks$tests$p_value[1] <= 1)
  expect_true(is.finite(ks$tests$statistic[2]))
  expect_true(ks$outside_band >= 0 && ks$outside_band <= 1)
  expect_type(ks$last_ring_excludes_zero, "logical")
  expect_true(ks$lag_edf > 0)
  expect_equal(ks$n_obs, 150L)
  expect_identical(ks$settings[c("n_rings", "k", "k_test")],
                   list(n_rings = 32L, k = 20L, k_test = 5L))
  expect_equal(ks$settings$ring_width, ks$settings$outer_radius / 32)

  # The default covariate is the first optimized kernel-mean covariate.
  expect_identical(kernel_shape_check(fit)$tests, ks$tests)
})

test_that("kernel ring weights sum to beta / sd(x) for any number of rings", {
  skip_if_not_installed("mgcv")
  fit <- ksc_fixture()$fit
  target <- coef(fit$opt_mod)[["cont1"]] / fit$scl_params$sd[["cont1"]]
  for (r in c(32, 64)) {
    ks <- kernel_shape_check(fit, "cont1", n_rings = r)
    expect_equal(sum(ks$curve$kernel_weight * ks$settings$ring_width), target,
                 tolerance = 1e-8)
  }
})

test_that("the kernel model with its tangent directions matches the fit", {
  skip_if_not_installed("mgcv")
  fit <- ksc_fixture()$fit
  ks <- kernel_shape_check(fit, "cont1")
  # At the fitted sigma the tangent direction adds almost nothing, so the
  # null log-likelihood is the fitted model's.
  expect_lt(abs(ks$loglik[["kernel"]] - as.numeric(logLik(fit$opt_mod))), 0.05)
  expect_gte(ks$loglik[["augmented"]], ks$loglik[["kernel"]] - 1e-8)
  expect_equal(ks$tests$statistic[1],
               max(2 * (ks$loglik[["augmented"]] - ks$loglik[["kernel"]]), 0))
})

test_that("unsupported fits and arguments are refused with clear messages", {
  skip_if_not_installed("mgcv")
  fit <- ksc_fixture()$fit

  expect_error(kernel_shape_check(list()), "multiScaleR")
  expect_error(kernel_shape_check(structure(list(), class = "multiScaleR_bayes")),
               "Bayesian")
  bad <- fit; bad$kernel_inputs$binned <- NULL
  expect_error(kernel_shape_check(bad, "cont1"), "distance bins")
  bad <- fit; bad$kernel_inputs$kernel <- "fixed"
  expect_error(kernel_shape_check(bad, "cont1"), "gaussian, exp, and expow")
  expect_error(kernel_shape_check(fit, "nope"), "optimized kernel-mean covariate")
  bad <- fit; bad$backend <- "profile_glm"
  expect_error(kernel_shape_check(bad, "cont1"), "refit")
  bad <- fit; class(bad$opt_mod) <- c("negbin", "glm", "lm")
  expect_error(kernel_shape_check(bad, "cont1"), "stats::glm\\(\\) only")
  bad <- fit; bad$opt_mod$family <- quasipoisson()
  expect_error(kernel_shape_check(bad, "cont1"), "families")
  bad <- fit; bad$join_by <- data.frame(id = 1)
  expect_error(kernel_shape_check(bad, "cont1"), "join_by")
  # Rows that do not match the prepared points stop the check.
  bad <- fit; bad$opt_context$complete_idx <- rev(seq_len(150))
  expect_error(kernel_shape_check(bad, "cont1"), "could not be matched")
  bad <- fit; bad$opt_context$complete_idx <- seq_len(149)
  expect_error(kernel_shape_check(bad, "cont1"), "one model row per prepared point")

  # Other terms built from the checked covariate
  dat <- data.frame(y = fit$opt_mod$y, cont1 = model.frame(fit$opt_mod)$cont1,
                    x = rep(c(-1, 1), 75))
  bad <- fit; bad$opt_mod <- glm(y ~ cont1 + I(cont1^2), family = poisson, data = dat)
  expect_error(kernel_shape_check(bad, "cont1"), "linear main")
  bad <- fit; bad$opt_mod <- glm(y ~ cont1 * x, family = poisson, data = dat)
  expect_error(kernel_shape_check(bad, "cont1"), "linear main")
  bad <- fit; bad$opt_mod <- glm(y ~ 0 + cont1, family = poisson, data = dat)
  expect_error(kernel_shape_check(bad, "cont1"), "intercept")

  # Arguments
  expect_error(kernel_shape_check(fit, n_rings = 4), "n_rings")
  expect_error(kernel_shape_check(fit, k_test = 40), "k_test")
  expect_error(kernel_shape_check(fit, k = 2.5), "k")
  expect_error(kernel_shape_check(fit, level = 1), "level")
  expect_warning(ks16 <- kernel_shape_check(fit, n_rings = 16), "fewer than 32")
  expect_equal(nrow(ks16$curve), 16L)
})

test_that("print() and plot() describe the check", {
  skip_if_not_installed("mgcv")
  ks <- kernel_shape_check(ksc_fixture()$fit, "cont1")
  expect_output(print(ks), "Kernel shape check \\(experimental\\)")
  expect_output(print(ks), "Augmented likelihood-ratio test: chi-square = .* on 5 df")
  expect_output(print(ks), "descriptive")
  utils::capture.output(shown <- withVisible(print(ks)))
  expect_false(shown$visible)
  expect_identical(shown$value, ks)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  g <- plot(ks)
  expect_s3_class(g, "ggplot")
  expect_error(plot.msr_kernel_shape_check(list()), "msr_kernel_shape_check")
})

test_that("lean and full preparations give the same check", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  full <- ksc_fixture(store_cell_data = TRUE)$fit
  lean <- ksc_fixture(store_cell_data = FALSE)$fit
  a <- kernel_shape_check(full, "cont1")
  b <- kernel_shape_check(lean, "cont1")
  expect_equal(b$curve$distance, a$curve$distance, tolerance = 1e-10)
  expect_equal(b$curve$ring_weight, a$curve$ring_weight, tolerance = 1e-4)
  expect_equal(b$tests$statistic, a$tests$statistic, tolerance = 1e-4)
})

test_that("an exponential power fit adds a shape direction", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  fit <- ksc_fixture(kernel = "expow")$fit
  ks <- kernel_shape_check(fit)
  expect_identical(ks$kernel, "expow")
  expect_equal(ks$shape, fit$shape_est["cont1", "Mean"])
  expect_equal(ks$tests$df[1], 5)
  expect_lt(abs(ks$loglik[["kernel"]] - as.numeric(logLik(fit$opt_mod))), 0.05)
  target <- coef(fit$opt_mod)[["cont1"]] / fit$scl_params$sd[["cont1"]]
  expect_equal(sum(ks$curve$kernel_weight * ks$settings$ring_width), target,
               tolerance = 1e-8)
  expect_output(print(ks), "shape = ")
})

test_that("offsets and prior weights carry into the lag model and the test", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  fx <- ksc_fixture()
  true_x <- fx$sim$df$cont1      # kernel mean at the true scale, standardized

  # Poisson counts with an exposure offset
  set.seed(41)
  area <- runif(150, 0.5, 2)
  dat <- data.frame(y = rpois(150, area * exp(1 + 0.6 * true_x)), area = area,
                    fx$ki$kernel_dat)
  m <- glm(y ~ cont1 + offset(log(area)), family = poisson, data = dat)
  fit <- multiScale_optim(m, fx$ki, verbose = FALSE)
  ks <- kernel_shape_check(fit, "cont1")
  expect_lt(abs(ks$loglik[["kernel"]] - as.numeric(logLik(fit$opt_mod))), 0.05)
  expect_equal(ks$tests$df[1], 5)

  # Binomial successes out of varying numbers of trials
  set.seed(42)
  trials <- sample(1:6, 150, replace = TRUE)
  succ <- rbinom(150, trials, plogis(-0.3 + 0.8 * true_x))
  dat_b <- data.frame(succ = succ, fail = trials - succ, fx$ki$kernel_dat)
  mb <- glm(cbind(succ, fail) ~ cont1, family = binomial, data = dat_b)
  fit_b <- multiScale_optim(mb, fx$ki, verbose = FALSE)
  ks_b <- kernel_shape_check(fit_b, "cont1")
  expect_lt(abs(ks_b$loglik[["kernel"]] - as.numeric(logLik(fit_b$opt_mod))), 0.05)
  expect_equal(ks_b$tests$df[1], 5)
  expect_true(ks_b$tests$p_value[1] >= 0 && ks_b$tests$p_value[1] <= 1)
})

test_that("other covariates and dropped rows are handled", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  rs <- sim_rast(dim = 100, resolution = 10, user_seed = 3)
  layers <- c(rs$cont1, rs$cont2)
  sim <- sim_dat(alpha = 1, beta = c(0.6, 0.4), kernel = "gaussian",
                 type = "count", n_points = 150, raster_stack = layers,
                 sigma = c(60, 100), max_D = 250, user_seed = 5)
  ki <- kernel_prep(pts = sim$pts, raster_stack = layers, max_D = 250,
                    kernel = "gaussian", verbose = FALSE)
  set.seed(43)
  x2 <- rnorm(150)
  x2[c(3, 40, 77, 101, 150)] <- NA   # glm() drops these five rows
  dat <- data.frame(y = sim$obs, x2 = x2, ki$kernel_dat)
  m <- glm(y ~ cont1 + cont2 + x2, family = poisson, data = dat)
  fit <- suppressWarnings(multiScale_optim(m, ki, verbose = FALSE))
  expect_equal(length(fit$opt_context$complete_idx), 145L)

  ks1 <- kernel_shape_check(fit)
  expect_identical(ks1$covariate, "cont1")
  expect_equal(ks1$n_obs, 145L)
  expect_lt(abs(ks1$loglik[["kernel"]] - as.numeric(logLik(fit$opt_mod))), 0.05)
  ks2 <- kernel_shape_check(fit, "cont2")
  expect_identical(ks2$covariate, "cont2")
  expect_lt(abs(ks2$loglik[["kernel"]] - as.numeric(logLik(fit$opt_mod))), 0.05)
  target <- coef(fit$opt_mod)[["cont2"]] / fit$scl_params$sd[["cont2"]]
  expect_equal(sum(ks2$curve$kernel_weight * ks2$settings$ring_width), target,
               tolerance = 1e-8)
})

test_that("more rings change the lag curve only within its band", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  fit <- ksc_fixture()$fit
  k32 <- kernel_shape_check(fit, "cont1", n_rings = 32)
  k64 <- kernel_shape_check(fit, "cont1", n_rings = 64)
  at32 <- stats::approx(k64$curve$distance, k64$curve$ring_weight,
                        xout = k32$curve$distance, rule = 2)$y
  outside <- mean(at32 < k32$curve$lower | at32 > k32$curve$upper)
  expect_lte(outside, 0.1)
})

test_that("near-positive, far-negative effects of one layer are flagged", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  rs <- sim_rast(dim = 100, resolution = 10, user_seed = 11)
  two <- c(rs$cont1, rs$cont1)
  names(two) <- c("near", "far")
  sim <- sim_dat(alpha = 1, beta = c(0.6, -0.5), kernel = "gaussian",
                 type = "count", n_points = 200, raster_stack = two,
                 sigma = c(25, 120), max_D = 250, user_seed = 22)
  hab <- rs$cont1
  names(hab) <- "hab"
  ki <- kernel_prep(pts = sim$pts, raster_stack = hab, max_D = 250,
                    kernel = "gaussian", verbose = FALSE)
  m <- glm(y ~ hab, family = poisson,
           data = data.frame(y = sim$obs, ki$kernel_dat))
  fit <- multiScale_optim(m, ki, verbose = FALSE)
  ks <- kernel_shape_check(fit, "hab")
  expect_lt(ks$tests$p_value[1], 0.001)
  expect_gt(ks$tests$statistic[2], 2)
  expect_gt(ks$outside_band, 0)
})
