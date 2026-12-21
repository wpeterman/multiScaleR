# profile_sigma(method = "profile"), refine = TRUE, the zero-effect check,
# and profile_sigma_pair().

# Two correlated layers with Poisson counts, fitted with the analytic backend.
make_pair_fixture <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    rs <- sim_rast(dim = 100, resolution = 10, user_seed = 11)
    mix <- 0.6 * rs[["cont2"]] + 0.4 * rs[["cont1"]]
    mm <- terra::minmax(mix)
    mix <- (mix - mm[1]) / (mm[2] - mm[1])
    layers <- c(rs[["cont2"]], mix)
    names(layers) <- c("habA", "habB")
    sim <- sim_dat(alpha = 0.5, beta = c(0.6, 0.5), kernel = "gaussian",
                   sigma = c(40, 100), type = "count", n_points = 90,
                   raster_stack = layers, max_D = 300, user_seed = 11)
    inputs <- kernel_prep(pts = sim$pts, raster_stack = layers, max_D = 300,
                          kernel = "gaussian", bin = TRUE, verbose = FALSE)
    df <- data.frame(y = sim$df$y, inputs$kernel_dat)
    model <- glm(y ~ habA + habB, family = poisson(), data = df)
    pglm <- suppressWarnings(multiScale_optim(model, inputs, backend = "profile_glm",
                                              n_cores = 1, verbose = FALSE))
    cache <<- list(inputs = inputs, model = model, pglm = pglm)
    cache
  }
})

# The same model fitted with the refit backend. Only tests that skip on CRAN
# use it, so it is fitted on first use.
make_pair_refit <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      fix <- make_pair_fixture()
      cache <<- suppressWarnings(multiScale_optim(fix$model, fix$inputs, n_cores = NULL,
                                                  verbose = FALSE))
    }
    cache
  }
})

# A response with no effect of habB, fitted with the analytic backend on
# first use.
make_pair_null_fit <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      inputs <- make_pair_fixture()$inputs
      # Counts that depend on habA alone, so habB has no effect.
      set.seed(5)
      eta <- 0.5 + 0.6 * as.numeric(scale(inputs$kernel_dat$habA))
      df_null <- data.frame(y = rpois(nrow(inputs$kernel_dat), exp(eta)),
                            inputs$kernel_dat)
      model_null <- glm(y ~ habA + habB, family = poisson(), data = df_null)
      cache <<- suppressWarnings(multiScale_optim(model_null, inputs,
                                                  backend = "profile_glm",
                                                  n_cores = 1, verbose = FALSE))
    }
    cache
  }
})

# Profiles that several tests read, computed once: `expr` is evaluated only
# the first time `key` is requested.
pair_profile <- local({
  store <- list()
  function(key, expr) {
    if (is.null(store[[key]])) store[[key]] <<- expr
    store[[key]]
  }
})

# A synthetic solver with two basins for the nuisance scale. The warm path
# from the estimate stays in basin A (value z^2), while an independent start
# reaches basin B (value 1 + (z - 3)^2 / 2), a second supported region.
two_basin_solver <- function(unusable_at = numeric()) {
  basin <- function(z, b) if (b > .5) 1 + (z - 3)^2 / 2 else z^2
  list(
    coord = function(s) log(s), sigma = function(z) exp(z),
    value_hat = 0, par_hat = c(0, 0), warm = TRUE,
    starts = rbind(c(0, 0), c(0, 1)),
    sigmas = function(par) exp(par[1]),
    fit = function(j, coord, starts) {
      v <- vapply(seq_len(nrow(starts)), function(i) basin(coord, starts[i, 2]), numeric(1))
      k <- which.min(v)
      list(value = v[k], par = c(coord, as.numeric(starts[k, 2] > .5)),
           usable = !any(abs(coord - unusable_at) < 1e-9))
    },
    zero = function(j, starts = NULL) NULL)
}

test_that("profile curves confirm values outside the cutoff and carry improvements", {
  solver <- two_basin_solver()
  z <- c(-2, -1, 0, 1, 2, 2.5, 3, 3.5, 4, 5)
  spec <- list(coord = solver$coord, sigma_hat = 1, solver = solver,
               value_hat = 0, par_hat = c(0, 0))
  cutoff <- qchisq(.95, 1) / 2
  cv <- multiScaleR:::.msr_profile_curve(1L, exp(z), spec, cutoff)

  expect_equal(log(cv$sigma), z)
  # Basin B supports z from 2 to 4, which the warm path from z = 0 missed.
  expect_equal(cv$value < cutoff, c(FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(cv$value[z >= 2], 1 + (z[z >= 2] - 3)^2 / 2)
  expect_equal(vapply(cv$par[z >= 2], `[`, numeric(1), 2), rep(1, sum(z >= 2)))
  # Every value outside the cutoff on the warm path was confirmed.
  expect_true(cv$verified[z == -2] && cv$verified[z == 5])
  # The stored solution of every point belongs to that point.
  expect_equal(vapply(cv$par, `[`, numeric(1), 1), z)
})

test_that("refined profile points keep their own solutions", {
  solver <- two_basin_solver()
  spec <- list(coord = solver$coord, sigma_hat = 1, solver = solver,
               value_hat = 0, par_hat = c(0, 0))
  cutoff <- qchisq(.95, 1) / 2
  base <- exp(seq(-2, 5, length.out = 6))
  cv <- multiScaleR:::.msr_profile_curve(1L, base, spec, cutoff, refine = TRUE)

  expect_true(all(base %in% cv$sigma))
  expect_lte(length(cv$sigma), length(base) + 1L + 20L)
  expect_false(is.unsorted(cv$sigma))
  expect_equal(vapply(cv$par, `[`, numeric(1), 1), log(cv$sigma))
  # Every crossing of the cutoff is bracketed more finely than 0.1 on log sigma.
  inside <- cv$value < cutoff
  cross <- which(inside[-1] != inside[-length(inside)])
  expect_gt(length(cross), 0L)
  expect_true(all(diff(log(cv$sigma))[cross] <= 0.1 + 1e-12))
})

test_that("an unusable refit outside the cutoff is labeled unconverged", {
  solver <- two_basin_solver(unusable_at = -2)
  spec <- list(coord = solver$coord, sigma_hat = 1, solver = solver,
               value_hat = 0, par_hat = c(0, 0))
  cv <- multiScaleR:::.msr_profile_curve(1L, exp(c(-2, -1, 0, 1)), spec,
                                         qchisq(.95, 1) / 2)
  expect_false(cv$usable[1])
  expect_true(all(cv$usable[-1]))
})

test_that("warm root-finding gives the same limit with fewer verified refits", {
  calls <- list()
  value <- function(z) z^2
  at <- function(z, verify = TRUE) {
    calls[[length(calls) + 1L]] <<- verify
    value(z)
  }
  cutoff <- qchisq(.95, 1) / 2
  cold <- multiScaleR:::.msr_profile_limit(at, 0, 3, cutoff, tol = 1e-8)
  n_cold <- sum(unlist(calls))
  calls <- list()
  warm <- multiScaleR:::.msr_profile_limit(at, 0, 3, cutoff, tol = 1e-8, warm_root = TRUE)
  n_warm <- sum(unlist(calls))
  expect_equal(warm$endpoint, cold$endpoint)
  expect_equal(warm$endpoint, sqrt(cutoff), tolerance = 1e-6)
  expect_lt(n_warm, n_cold)
})

test_that("the zero-effect check accepts only terms that vanish at zero", {
  set.seed(2)
  d <- data.frame(y = rpois(40, 2), a = rnorm(40), b = rnorm(40), g = gl(4, 10))
  check_model <- function(m) {
    x <- list(opt_context = list(fitted_mod = m, data_template = d, mod_class = "glm"))
    multiScaleR:::.msr_zero_effect_ok(x, "a")
  }
  check <- function(formula) check_model(glm(formula, family = poisson(), data = d))
  expect_true(check(y ~ a + b))
  expect_true(check(y ~ a * b))
  expect_true(check(y ~ a + I(a^2) + b))
  expect_true(check(y ~ a:g + b))
  expect_true(check(y ~ log(a^2 + 1) + b))
  expect_false(check(y ~ exp(a) + b))
  expect_false(check(y ~ poly(a, 2) + b))
  expect_false(check(y ~ b + offset(a / 10)))
  # The covariate is used outside the formula, here as prior weights.
  expect_false(check_model(glm(y ~ a + b, family = poisson(), data = d,
                               weights = exp(a / 10))))
  expect_false(check(y ~ b))
  m <- glm(y ~ a + b, family = poisson(), data = d)
  x <- list(opt_context = list(fitted_mod = m, data_template = d, mod_class = "glm",
                               refit_fn = function(...) NULL))
  expect_false(multiScaleR:::.msr_zero_effect_ok(x, "a"))
  x$opt_context$refit_fn <- NULL
  expect_false(with_mocked_bindings(
    multiScaleR:::.msr_zero_effect_ok(x, "a"),
    .msr_model_formulas = function(...) list(y ~ a + b + (a | g)),
    .package = "multiScaleR"))
})

test_that("a slice keeps its values and adds the profile settings", {
  fix <- make_pair_fixture()
  prof <- pair_profile("slice4", profile_sigma(fix$pglm, n_pts = 4, metric = "LL",
                                                verbose = FALSE))
  expect_identical(prof$method, "slice")
  expect_false(prof$refine)
  expect_equal(nrow(prof$profiles), 8L)
  # The analytic backends add the exact slope of each value.
  expect_named(prof$profiles, c("variable", "sigma", "LL", "AICc", "slope"))
  expect_null(prof$cutoff)
  expect_null(prof$ridge)
})

test_that("method = 'profile' refits the other scales on the analytic backend", {
  fix <- make_pair_fixture()
  x <- fix$pglm
  slice <- pair_profile("slice5", profile_sigma(x, n_pts = 5, metric = "LL",
                                                 verbose = FALSE))
  prof <- pair_profile("profile5", profile_sigma(x, n_pts = 5, metric = "LL",
                                                  verbose = FALSE, method = "profile"))
  P <- prof$profiles
  ll_hat <- -x$optim_results$value

  expect_identical(prof$method, "profile")
  expect_true(all(c("status", "verified", "supported") %in% names(P)))
  expect_equal(nrow(P), 2L * 6L)   # 5 grid values plus the estimate
  expect_equal(prof$cutoff, ll_hat - qchisq(.95, 1) / 2)
  # The estimate is a row, at the fitted log-likelihood.
  for (v in rownames(x$scale_est)) {
    row <- P[P$variable == v & abs(P$sigma - x$scale_est[v, "Mean"]) < 1e-8, ]
    expect_equal(nrow(row), 1L)
    expect_equal(row$LL, ll_hat)
  }
  # A profile can only lie on or above the slice.
  m <- merge(P, slice$profiles, by = c("variable", "sigma"))
  expect_true(all(m$LL.x >= m$LL.y - 1e-6))
  expect_equal(P$supported, P$LL > prof$cutoff)
  expect_true(all(P$status == "profile"))
  # The ridge reports every scale at each solution, the profiled one included.
  expect_named(prof$ridge, c("variable", "sigma", "habA", "habB"))
  own <- ifelse(prof$ridge$variable == "habA", prof$ridge$habA, prof$ridge$habB)
  expect_equal(own, prof$ridge$sigma)
  expect_named(prof$zero_effect, c("habA", "habB"))
  expect_true(all(prof$zero_effect <= ll_hat + 1e-6))
  expect_false(any(prof$better_optimum))
})

test_that("method = 'profile' agrees across the refit and analytic backends", {
  skip_on_cran()
  fix <- make_pair_fixture()
  grid <- c(40, 80, 160)
  a <- pair_profile("profile_grid", profile_sigma(fix$pglm, sigma_values = grid,
                                                  metric = "LL", verbose = FALSE,
                                                  method = "profile"))$profiles
  b <- suppressWarnings(profile_sigma(make_pair_refit(), sigma_values = grid,
                                      metric = "LL", verbose = FALSE,
                                      method = "profile"))$profiles
  m <- merge(a[a$sigma %in% grid, ], b[b$sigma %in% grid, ], by = c("variable", "sigma"))
  expect_equal(nrow(m), 6L)
  expect_equal(m$LL.x, m$LL.y, tolerance = 1e-3)
})

test_that("refine = TRUE adds values and keeps the base grid", {
  fix <- make_pair_fixture()
  x <- fix$pglm
  plain <- pair_profile("slice5", profile_sigma(x, n_pts = 5, metric = "LL",
                                                 verbose = FALSE))
  refined <- profile_sigma(x, n_pts = 5, metric = "LL", verbose = FALSE, refine = TRUE)
  expect_true(refined$refine)
  expect_identical(refined$method, "slice")
  for (v in rownames(x$scale_est)) {
    r <- refined$profiles[refined$profiles$variable == v, ]
    p <- plain$profiles[plain$profiles$variable == v, ]
    expect_gt(nrow(r), nrow(p))
    expect_lte(nrow(r), nrow(p) + 1L + 20L)
    expect_false(is.unsorted(r$sigma))
    expect_equal(r$LL[match(p$sigma, r$sigma)], p$LL)
  }
})

test_that("the zero-effect check certifies a covariate without an effect", {
  skip_on_cran()
  x <- make_pair_null_fit()
  prof <- profile_sigma(x, n_pts = 4, metric = "LL", verbose = FALSE, method = "profile")
  expect_gt(prof$zero_effect[["habB"]], prof$cutoff)
  expect_true(all(prof$profiles$supported[prof$profiles$variable == "habB"]))
  # summary(profile = TRUE) returns the whole search range for habB.
  sm <- summary(x, profile = TRUE)$opt_scale
  expect_equal(unname(unlist(sm["habB", c("2.5%", "97.5%")])), c(x$min_D, x$max_D),
               tolerance = 1e-8)
  expect_identical(unname(attr(sm, "interval_method")["habB"]), "profile-bound-limited")
})

test_that("analytic profile limits sit on the cutoff", {
  skip_on_cran()
  fix <- make_pair_fixture()
  x <- fix$pglm
  pr <- multiScaleR:::.msr_profile_likelihood_intervals(x)
  target <- x$optim_results$value + qchisq(.95, 1) / 2
  for (j in 1:2) for (side in 1:2) {
    if (pr$bound_limited[j, side]) next
    z <- log(pr$intervals[j, side] / x$kernel_inputs$unit_conv)
    expect_equal(multiScaleR:::.msr_profile_at(x, j, z), target, tolerance = 1e-3)
  }
})

test_that("a profile that beats the fit warns", {
  skip_on_cran()
  fix <- make_pair_fixture()
  x <- fix$pglm
  orig <- multiScaleR:::.msr_analytic_profile_fit
  expect_warning(
    prof <- with_mocked_bindings(
      profile_sigma(x, sigma_values = c(40, 80, 160), verbose = FALSE, method = "profile"),
      .msr_analytic_profile_fit = function(object, index, value, starts, ...) {
        fit <- orig(object, index, value, starts, ...)
        if (!is.null(fit) && identical(index, 1L)) fit$value <- object$optim_results$value - 0.5
        fit
      },
      .package = "multiScaleR"),
    "missed its optimum")
  expect_true(prof$better_optimum[["habA"]])
})

test_that("a failed profile refit gives NA with a status", {
  skip_on_cran()
  x <- make_pair_refit()
  orig <- multiScaleR:::profile_eval
  unit <- x$kernel_inputs$unit_conv
  prof <- suppressWarnings(with_mocked_bindings(
    profile_sigma(x, sigma_values = c(40, 80, 250), verbose = FALSE, method = "profile"),
    profile_eval = function(object, fixed_index, fixed_value, start_full, lower, upper, ...) {
      if (identical(fixed_index, 1L) && abs(fixed_value * unit - 250) < 1e-8)
        return(list(value = 1e20, par_full = start_full, convergence = 1))
      orig(object, fixed_index, fixed_value, start_full, lower, upper, ...)
    },
    .package = "multiScaleR"))
  row <- prof$profiles[prof$profiles$variable == "habA" & prof$profiles$sigma == 250, ]
  expect_identical(row$status, "failed")
  expect_true(is.na(row$LL))
  expect_true(all(is.finite(prof$profiles$LL[prof$profiles$status != "failed"])))
})

test_that("a failed slice refit gives NA instead of the optimizer penalty", {
  fix <- make_core_fixture()
  calls <- 0L
  prof <- with_mocked_bindings(
    profile_sigma(fix$opt, n_pts = 4, verbose = FALSE),
    kernel_scale_fn = function(...) {
      calls <<- calls + 1L
      if (calls == 2L) 1e60 else 10
    },
    .package = "multiScaleR")
  expect_equal(sum(is.na(prof$profiles$LL)), 1L)
  expect_equal(prof$profiles$LL[!is.na(prof$profiles$LL)], rep(-10, 3))
})

test_that("method = 'profile' refuses unsupported fits", {
  fix <- make_pair_fixture()
  x <- fix$pglm
  clogit <- x
  clogit$backend <- "conditional_logit"
  expect_error(profile_sigma(clogit, n_pts = 3, method = "profile", verbose = FALSE),
               "not available for conditional_logit")
  expect_error(with_mocked_bindings(
    profile_sigma(x, n_pts = 3, method = "profile", verbose = FALSE),
    .msr_hard_radius_covariates = function(...) "habB",
    .package = "multiScaleR"), "hard radius")
  expect_error(profile_sigma(x, n_pts = 3, level = 1, verbose = FALSE), "level")
  expect_error(profile_sigma(x, n_pts = 3, refine = NA, verbose = FALSE), "refine")
})

test_that("profile_sigma_pair maps the joint region of two scales", {
  skip_on_cran()
  fix <- make_pair_fixture()
  x <- fix$pglm
  pp <- profile_sigma_pair(x, n_pts = 5, verbose = FALSE)
  s <- pp$surface
  expect_s3_class(pp, "sigma_profile_pair")
  expect_identical(pp$pair, c("habA", "habB"))
  expect_named(s, c("habA", "habB", "LL", "status", "supported"))
  expect_equal(nrow(s), 36L)   # (5 + 1)^2 with the estimates on each axis
  expect_equal(pp$cutoff, -x$optim_results$value - qchisq(.95, 2) / 2)
  est <- s[abs(s$habA - pp$opt_sigma[["habA"]]) < 1e-8 &
             abs(s$habB - pp$opt_sigma[["habB"]]) < 1e-8, ]
  expect_equal(est$LL, -x$optim_results$value)
  expect_true(est$supported)
  expect_equal(s$supported, s$LL > pp$cutoff)
  # With two Gaussian scales the slice and the profile are the same surface.
  sl <- profile_sigma_pair(x, n_pts = 5, method = "slice", verbose = FALSE)
  expect_equal(sl$surface$LL, s$LL, tolerance = 1e-6)
  # Each ridge gives the best value of the other scale at each grid value.
  expect_equal(nrow(pp$ridge$habA), 6L)
  expect_equal(max(pp$ridge$habA$LL), max(s$LL))

  open_null_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  g <- plot(pp)
  expect_s3_class(g, "ggplot")

  expect_error(profile_sigma_pair(make_core_fixture()$opt, verbose = FALSE), "one optimized")
  expect_error(profile_sigma_pair(x, pair = c("habA", "nope"), verbose = FALSE), "pair")
})

test_that("plot.sigma_profile draws the cutoff for a profile", {
  fix <- make_pair_fixture()
  prof <- pair_profile("profile5", profile_sigma(fix$pglm, n_pts = 5, metric = "LL",
                                                  verbose = FALSE, method = "profile"))
  open_null_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  plots <- plot(prof)
  layers <- vapply(plots$habA$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomHline" %in% layers)
  slice_plots <- plot(pair_profile("slice4", profile_sigma(fix$pglm, n_pts = 4, metric = "LL",
                                                           verbose = FALSE)))
  layers <- vapply(slice_plots$habA$layers, function(l) class(l$geom)[1], character(1))
  expect_false("GeomHline" %in% layers)
})

test_that("a parallel profile matches the serial profile", {
  skip_on_cran()
  cores <- suppressWarnings(parallel::detectCores(logical = FALSE))
  if (is.na(cores) || cores < 2) skip("Needs at least 2 physical cores.")
  refit <- make_pair_refit()
  grid <- c(40, 80, 160)
  serial <- suppressWarnings(profile_sigma(refit, sigma_values = grid, verbose = FALSE,
                                           method = "profile"))
  parallel <- suppressWarnings(profile_sigma(refit, sigma_values = grid, verbose = FALSE,
                                             method = "profile", n_cores = 2))
  expect_equal(parallel$profiles, serial$profiles, tolerance = 1e-8)
  expect_equal(parallel$ridge, serial$ridge, tolerance = 1e-8)
})

test_that("lower and upper warm chains reproduce the joint curve", {
  solver <- two_basin_solver()
  z <- c(-2, -1, 0, 1, 2, 2.5, 3, 3.5, 4, 5)
  spec <- list(coord = solver$coord, sigma_hat = 1, solver = solver,
               value_hat = 0, par_hat = c(0, 0))
  cutoff <- qchisq(.95, 1) / 2
  both <- multiScaleR:::.msr_profile_curve(1L, exp(z), spec, cutoff)
  lower <- multiScaleR:::.msr_profile_curve(1L, exp(z), spec, cutoff, side = "lower")
  upper <- multiScaleR:::.msr_profile_curve(1L, exp(z), spec, cutoff, side = "upper")
  expect_true(all(lower$sigma <= 1) && all(upper$sigma >= 1))
  joined <- multiScaleR:::.msr_profile_join(lower, upper)
  expect_equal(joined$sigma, both$sigma)
  expect_equal(joined$value, both$value)
  expect_equal(joined$verified, both$verified)
})

test_that("analytic slopes match finite differences", {
  fix <- make_pair_fixture()
  x <- fix$pglm
  h <- 1e-4
  unit <- x$kernel_inputs$unit_conv
  slice_fn <- multiScaleR:::.msr_backend_slice_fn(x)
  sl <- profile_sigma(x, sigma_values = c(40, 80, 160), metric = "LL", verbose = FALSE)
  fd <- vapply(seq_len(nrow(sl$profiles)), function(i) {
    j <- match(sl$profiles$variable[i], rownames(x$scale_est))
    z <- log(sl$profiles$sigma[i] / unit)
    -(as.numeric(slice_fn(j, z + h)) - as.numeric(slice_fn(j, z - h))) / (2 * h)
  }, numeric(1))
  expect_equal(sl$profiles$slope, fd, tolerance = 1e-3)
  # A profile value's slope is the slope of the profile itself.
  pr <- pair_profile("profile_grid", profile_sigma(x, sigma_values = c(40, 80, 160),
                                                   metric = "LL", verbose = FALSE,
                                                   method = "profile"))
  P <- pr$profiles
  est <- abs(P$sigma - x$scale_est[P$variable, "Mean"]) < 1e-8
  expect_equal(P$slope[est], c(0, 0), tolerance = 1e-3)
  i <- which(P$variable == "habB" & P$sigma == 160)
  cutoff <- x$optim_results$value + qchisq(.95, 1) / 2
  solver <- multiScaleR:::.msr_profile_solver(x, cutoff)
  start <- x$profile_fit$par
  start[1:2] <- log(unlist(pr$ridge[i, c("habA", "habB")]) / unit)
  v <- vapply(log(160 / unit) + c(-h, h), function(z)
    solver$fit(2L, z, rbind(start))$value, numeric(1))
  expect_equal(P$slope[i], -(v[2] - v[1]) / (2 * h), tolerance = 1e-3)
})

test_that("Hermite curves pass through the values without overshoot", {
  x <- log(c(10, 20, 40, 80))
  y <- c(0, 1, 1.5, 1.6)
  m <- c(2, 1.2, 0.4, 0.1) / diff(x)[c(1, 1, 2, 3)]
  cv <- multiScaleR:::.msr_hermite_curve(x, y, m)
  expect_equal(cv$y[match(x, cv$x)], y)
  expect_false(is.unsorted(cv$y))   # monotone values give a monotone curve
  # Slopes that both point against the values are flattened, not followed.
  bad <- multiScaleR:::.msr_hermite_curve(x[1:2], c(0, 1), c(-1, -1))
  expect_gte(min(bad$y), 0)
  expect_lte(max(bad$y), 1)
  # Slopes of opposite sign mark a turning point, which the curve keeps.
  dip <- multiScaleR:::.msr_hermite_curve(x[1:2], c(0, 1), c(-5, 1))
  expect_lt(min(dip$y), 0)
  # Missing slopes fall back to straight lines.
  na <- multiScaleR:::.msr_hermite_curve(x, y, c(NA, NA, NA, NA))
  expect_equal(na$y, y)
})

test_that("profile_eval reuses exactly repeated refits from its cache", {
  fix <- make_core_fixture()
  x <- fix$opt
  bounds <- multiScaleR:::parameter_bounds(x)
  calls <- 0L
  cache <- new.env(parent = emptyenv())
  orig <- multiScaleR:::kernel_scale_fn
  with_mocked_bindings({
    a <- multiScaleR:::profile_eval(x, 1L, x$optim_results$par, x$optim_results$par,
                                    bounds$lower, bounds$upper, cache = cache)
    n_first <- calls
    b <- multiScaleR:::profile_eval(x, 1L, x$optim_results$par, x$optim_results$par,
                                    bounds$lower, bounds$upper, cache = cache)
  }, kernel_scale_fn = function(...) { calls <<- calls + 1L; orig(...) },
  .package = "multiScaleR")
  expect_equal(n_first, 1L)
  expect_equal(calls, 1L)
  expect_identical(a$value, b$value)
})

test_that("plot.sigma_profile draws smooth curves from analytic slopes", {
  skip_on_cran()
  fix <- make_pair_fixture()
  prof <- pair_profile("slice4", profile_sigma(fix$pglm, n_pts = 4, metric = "LL",
                                                verbose = FALSE))
  open_null_device()
  on.exit(grDevices::dev.off(), add = TRUE)
  smooth <- plot(prof)
  straight <- plot(prof, smooth = FALSE)
  n_line <- function(p) nrow(p$layers[[1]]$data)
  expect_gt(n_line(smooth$habA), 4L)
  expect_equal(nrow(ggplot2::layer_data(straight$habA, 1L)), 4L)
  expect_error(plot(prof, smooth = NA), "smooth")
})
