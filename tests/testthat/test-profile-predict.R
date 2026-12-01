# profile_predict(): confidence limits that include scale uncertainty by a
# prediction-profile union. The tests follow the plan in the 2026-11-30 design
# note (profile-wise-prediction-20261130/DESIGN.md, section 8). The fast tests
# use mock objects and synthetic surfaces; tests that fit models are skipped on
# CRAN. No coverage simulation runs here.

# One Gaussian scale and Poisson counts, fitted with the analytic and refit
# backends, plus new points. Shared by several tests.
make_pp_one_fixture <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    rs <- sim_rast(dim = 60, resolution = 10, user_seed = 7)
    hab <- rs[["cont1"]]
    names(hab) <- "hab"
    sim <- sim_dat(alpha = 0.3, beta = 0.6, kernel = "gaussian", sigma = 50,
                   type = "count", n_points = 60, raster_stack = hab, max_D = 200,
                   user_seed = 3)
    inputs <- kernel_prep(pts = sim$pts, raster_stack = hab, max_D = 200,
                          kernel = "gaussian", bin = TRUE, verbose = FALSE)
    df <- data.frame(y = sim$df$y, inputs$kernel_dat)
    model <- glm(y ~ hab, family = poisson(), data = df)
    pglm <- suppressWarnings(multiScale_optim(model, inputs, backend = "profile_glm",
                                              n_cores = 1, verbose = FALSE))
    refit <- suppressWarnings(multiScale_optim(model, inputs, n_cores = NULL,
                                               verbose = FALSE))
    set.seed(9)
    xy <- cbind(stats::runif(8, 150, 450), stats::runif(8, 150, 450))
    new_inputs <- kernel_prep(pts = terra::vect(xy, crs = terra::crs(hab)),
                              raster_stack = hab, max_D = 200, kernel = "gaussian",
                              bin = TRUE, verbose = FALSE)
    newdata <- data.frame(row.names = rownames(new_inputs$kernel_dat))
    cache <<- list(hab = hab, inputs = inputs, df = df, model = model, pglm = pglm,
                   refit = refit, new_inputs = new_inputs, newdata = newdata,
                   pp = profile_predict(pglm, verbose = FALSE))
    cache
  }
})

# Two independent layers, Poisson counts, analytic backend.
make_pp_two_fixture <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    rs <- sim_rast(dim = 60, resolution = 10, user_seed = 11)
    layers <- c(rs[["cont2"]], rs[["cont1"]])
    names(layers) <- c("habA", "habB")
    sim <- sim_dat(alpha = 0.5, beta = c(0.8, 0.7), kernel = "gaussian",
                   sigma = c(30, 80), type = "count", n_points = 100,
                   raster_stack = layers, max_D = 200, user_seed = 11)
    inputs <- kernel_prep(pts = sim$pts, raster_stack = layers, max_D = 200,
                          kernel = "gaussian", bin = TRUE, verbose = FALSE)
    df <- data.frame(y = sim$df$y, inputs$kernel_dat)
    model <- glm(y ~ habA + habB, family = poisson(), data = df)
    fit <- suppressWarnings(multiScale_optim(model, inputs, backend = "profile_glm",
                                             n_cores = 1, verbose = FALSE))
    prof <- suppressWarnings(profile_sigma(fit, method = "profile", refine = TRUE,
                                           verbose = FALSE))
    cache <<- list(fit = fit, prof = prof)
    cache
  }
})

# Points at the cell centers of a small planar raster, prepared without
# distance bins, so cells at the points reproduce the point limits.
make_pp_raster_fixture <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    rs <- sim_rast(dim = 30, resolution = 10, user_seed = 21)
    hab <- rs[["cont1"]]
    names(hab) <- "hab"
    terra::crs(hab) <- "local"
    xy <- as.matrix(expand.grid(x = seq(55, 245, 30), y = seq(55, 245, 30)))
    pts <- terra::vect(xy, crs = "local")
    truth <- kernel_prep(pts, hab, max_D = 60, kernel = "gaussian", sigma = 20,
                         verbose = FALSE)
    set.seed(4)
    y <- stats::rpois(nrow(xy), exp(0.4 + 0.8 * as.numeric(scale(truth$kernel_dat$hab))))
    inputs <- kernel_prep(pts, hab, max_D = 60, kernel = "gaussian", verbose = FALSE)
    df <- data.frame(y = y, inputs$kernel_dat)
    fit <- suppressWarnings(multiScale_optim(glm(y ~ hab, family = poisson(), data = df),
                                             inputs, n_cores = NULL, verbose = FALSE))
    prof <- profile_sigma(fit, method = "profile", refine = TRUE, verbose = FALSE)
    cache <<- list(hab = hab, pts = pts, fit = fit, prof = prof,
                   points = profile_predict(fit, profile = prof, grid_points = 11,
                                            verbose = FALSE))
    cache
  }
})

# A refit-backend object that passes the refusal checks without a real fit.
mock_pp_fit <- function(backend = NULL) {
  df <- data.frame(y = c(1, 0, 2, 3, 1), x = c(.1, .4, .2, .9, .5))
  structure(list(backend = backend, optim_results = list(value = 10),
                 opt_mod = glm(y ~ x, family = poisson(), data = df),
                 scale_est = data.frame(Mean = 50, SE = 5, row.names = "x")),
            class = "multiScaleR")
}

test_that("profile_predict() refuses fits it does not support, with reasons", {
  expect_error(profile_predict(structure(list(), class = "multiScaleR_joint")),
               "multiScale_joint")
  expect_error(profile_predict(structure(list(), class = "multiScaleR_bayes")),
               "posterior_scales")
  expect_error(profile_predict(list(a = 1)), "multiScale_optim")
  expect_error(profile_predict(mock_pp_fit("conditional_logit")), "conditional_logit")
  expect_error(profile_predict(mock_pp_fit("joint_mixed")), "joint_mixed")
  no_ll <- mock_pp_fit()
  no_ll$optim_results$value <- NA_real_
  expect_error(profile_predict(no_ll), "log-likelihood")
  quasi <- mock_pp_fit()
  quasi$opt_mod <- suppressWarnings(glm(y ~ x, family = quasipoisson(),
                                        data = quasi$opt_mod$data))
  expect_error(profile_predict(quasi), "quasi families")
  nmix <- readRDS(system.file("extdata", "cache-user-guide-nmix.rds",
                              package = "multiScaleR"))
  expect_error(profile_predict(nmix, verbose = FALSE), "unmarked")
})

test_that("arguments are checked before any refitting", {
  fit <- mock_pp_fit()
  expect_error(profile_predict(fit, level = 1), "level")
  expect_error(profile_predict(fit, grid_points = 3), "at least 5")
  expect_error(profile_predict(fit, max_vectors = 1), "at least 2")
  expect_error(profile_predict(fit, n_cores = 0), "n_cores")
  # Raster input: source layers only, without kernel_inputs, and raster_args
  # only with a raster.
  r <- terra::rast(nrows = 2, ncols = 2)
  expect_error(profile_predict(fit, newdata = r, kernel_inputs = list()), "do not take")
  projected <- r
  attr(projected, "multiScaleR_projection") <- list(schema_version = 1L)
  expect_error(profile_predict(fit, newdata = projected), "source layers")
  expect_error(profile_predict(fit, raster_args = list(clamp = TRUE)), "only when")
  expect_error(profile_predict(fit, newdata = r, raster_args = list(cores = 2)),
               "names controls from")
})

test_that("a supplied profile must come from the same fit at the same level", {
  fit <- list(scale_est = data.frame(Mean = 50, row.names = "hab"))
  prof <- structure(list(method = "profile", level = 0.95, opt_sigma = c(hab = 50),
                         ridge = data.frame()), class = "sigma_profile")
  expect_identical(.msr_pp_profile(fit, prof, 0.95, integer(), NULL, FALSE), prof)
  expect_error(.msr_pp_profile(fit, prof, 0.9, integer(), NULL, FALSE),
               "must equal the level")
  slice <- prof
  slice$method <- "slice"
  expect_error(.msr_pp_profile(fit, slice, 0.95, integer(), NULL, FALSE),
               "method = \"profile\"")
  other <- prof
  other$opt_sigma <- c(hab = 60)
  expect_error(.msr_pp_profile(fit, other, 0.95, integer(), NULL, FALSE),
               "different fit")
  expect_error(.msr_pp_profile(fit, prof, 0.95, 1L, NULL, FALSE), "hard-radius")
})

test_that("the search box spans the supported profile values plus one on each side", {
  sigma <- c(10, 20, 40, 80, 160, 320)
  ll <- c(-9, -5, -1, 0, -1.5, -6)
  expect_equal(.msr_pp_box(sigma, ll, cut = -1.92, lower = 10, upper = 320), c(20, 320))
  expect_equal(.msr_pp_box(rev(sigma), rev(ll), cut = -1.2, lower = 10, upper = 320),
               c(20, 160))
  # Supported at the first value: the box stops at the search bound.
  expect_equal(.msr_pp_box(sigma, c(0, -1, -3, -5, -7, -9), cut = -1.92, 10, 320),
               c(10, 40))
})

test_that("the grid extends past a supported edge and refines near the cutoff", {
  # A quadratic surface in log sigma whose supported region spills past the
  # box along the second axis.
  store <- .msr_pp_store(c("a", "b"), 2L)
  ll_of <- function(S) -((log(S[, 1]) - log(50))^2 / 0.1 +
                           (log(S[, 2]) - log(100))^2 / 0.2)
  evaluate <- function(S) list(ll = ll_of(S), par = lapply(seq_len(nrow(S)),
                                                           function(i) S[i, ]))
  eval_free <- function(Z, src) store$add(Z, src, evaluate = evaluate)
  store$add(rbind(c(50, 100)), "estimate", ll = 0, par = list(c(50, 100)), path = 1:2)
  cut_now <- function() max(store$ll) - qchisq(.95, 1) / 2
  .msr_pp_grid(list(c(30, 80), c(60, 170)), 9L, 10, 500, eval_free, store, cut_now,
               verbose = FALSE)
  supported <- store$ll >= cut_now()
  expect_gt(sum(store$src == "refine"), 0L)
  # The supported region reaches about 54 and 186 on the second axis.
  expect_lt(min(store$S[store$src == "grid", 2]), 60)
  expect_gt(max(store$S[store$src == "grid", 2]), 170)
  # No supported grid value is left on an edge short of the search bounds.
  grid <- store$src %in% c("grid", "refine")
  for (k in 1:2) {
    edge <- range(store$S[grid, k])
    expect_false(any(supported & grid & store$S[, k] %in% edge &
                       store$S[, k] > 10 & store$S[, k] < 500))
  }
  # Repeated rows are stored once.
  n <- length(store$ll)
  store$add(store$S[1:5, , drop = FALSE], "grid", evaluate = evaluate)
  expect_length(store$ll, n)
})

test_that("thinning keeps the estimate and a spread of the vectors", {
  X <- exp(as.matrix(expand.grid(seq(3, 5, by = .1), seq(4, 6, by = .1))))
  keep <- .msr_pp_thin(X, first = 50L, n = 12L)
  expect_length(keep, 12L)
  expect_true(50L %in% keep)
  expect_false(is.unsorted(keep))
  # The value farthest from the estimate is kept, and no two kept values are
  # near duplicates on the unit-range log axes.
  far <- which(rowSums(abs(log(X) - rep(c(5, 6), each = nrow(X)))) < 1e-9)
  expect_true(far %in% keep)
  Z <- (log(X[keep, ]) - rep(c(3, 4), each = length(keep))) / 2
  expect_gt(min(stats::dist(Z)), 0.2)
})

test_that("a fit whose every scale is a hard radius gives the conditional limits", {
  skip_on_cran()
  f <- make_pp_one_fixture()
  sim <- sim_dat(alpha = 0.3, beta = 0.6, kernel = "fixed", sigma = 50, type = "count",
                 n_points = 60, raster_stack = f$hab, max_D = 150, user_seed = 3)
  inputs <- kernel_prep(pts = sim$pts, raster_stack = f$hab, max_D = 150,
                        kernel = "fixed", verbose = FALSE)
  df <- data.frame(y = sim$df$y, inputs$kernel_dat)
  # One start, without the screening search: the estimate does not matter here.
  fit <- suppressWarnings(multiScale_optim(glm(y ~ hab, family = poisson(), data = df),
                                           inputs, par = 50 / inputs$unit_conv,
                                           start_strategy = "single", n_cores = NULL,
                                           verbose = FALSE))
  pp <- profile_predict(fit, verbose = FALSE)
  expect_equal(pp$lower, pp$lower_conditional, tolerance = 1e-8)
  expect_equal(pp$upper, pp$upper_conditional, tolerance = 1e-8)
  expect_identical(attr(pp, "conditional_on"), "hab")
  expect_identical(attr(pp, "parameter_set"), "estimate")
  # The conditional limits are the link-scale Wald interval at the estimate.
  link <- predict(fit, type = "link", se.fit = TRUE, uncertainty = "conditional")
  z <- qnorm(0.975)
  expect_equal(pp$lower_conditional, exp(unname(link$fit - z * link$se.fit)),
               tolerance = 1e-8)
  expect_equal(pp$fit, exp(unname(link$fit)), tolerance = 1e-8)
})

test_that("the limits contain the conditional and sigma-only limits", {
  skip_on_cran()
  f <- make_pp_one_fixture()
  pp <- f$pp
  expect_s3_class(pp, "data.frame")
  expect_named(pp, c("fit", "lower", "upper", "lower_conditional", "upper_conditional",
                     "lower_sigma_hab", "upper_sigma_hab"))
  expect_identical(rownames(pp), rownames(f$df))
  tol <- 1e-10
  expect_true(all(pp$lower <= pp$lower_conditional + tol))
  expect_true(all(pp$upper >= pp$upper_conditional - tol))
  expect_true(all(pp$lower <= pp$lower_sigma_hab + tol))
  expect_true(all(pp$upper >= pp$upper_sigma_hab - tol))
  expect_true(all(pp$lower_sigma_hab <= pp$fit + tol & pp$upper_sigma_hab >= pp$fit - tol))
  # The conditional columns are the analytic conditional interval.
  ci <- predict(f$pglm, interval = "confidence", uncertainty = "conditional")
  expect_equal(pp$lower_conditional, unname(ci$lower), tolerance = 1e-8)
  expect_equal(pp$upper_conditional, unname(ci$upper), tolerance = 1e-8)
  expect_equal(pp$fit, unname(ci$fit), tolerance = 1e-8)

  v <- attr(pp, "vectors")
  expect_true(all(c("hab", "LL", "budget", "multiplier", "source") %in% names(v)))
  expect_true(all(v$budget >= 0))
  expect_equal(v$multiplier, sqrt(2 * v$budget))
  expect_equal(v$multiplier[v$source == "estimate"], qnorm(0.975), tolerance = 1e-8)
  expect_true(all(c("estimate", "profile", "grid") %in% v$source))
  expect_identical(attr(pp, "parameter_set"), "grid")
  expect_false(attr(pp, "approximate"))
  expect_identical(attr(pp, "construction"), "prediction_profile_union")
  contract <- attr(pp, "prediction_contract")
  expect_identical(contract$quantity, "expected_response")
  expect_identical(contract$uncertainty$kernel_parameters, "profile_wise_union")
  expect_true("observation_noise" %in% contract$uncertainty$omitted)
})

test_that("the limits lie within the union of full Wald intervals at the same vectors", {
  skip_on_cran()
  f <- make_pp_one_fixture()
  pp <- f$pp
  v <- attr(pp, "vectors")
  uc <- f$pglm$kernel_inputs$unit_conv
  z <- qnorm(0.975)
  lo <- hi <- NULL
  for (i in seq_len(nrow(v))) {
    p <- .msr_pp_link(.msr_pp_view(f$pglm, log(v$hab[i] / uc)), NULL, NULL)
    lo <- if (is.null(lo)) p$eta - z * p$se else pmin(lo, p$eta - z * p$se)
    hi <- if (is.null(hi)) p$eta + z * p$se else pmax(hi, p$eta + z * p$se)
  }
  expect_true(all(log(pp$lower) >= lo - 1e-8))
  expect_true(all(log(pp$upper) <= hi + 1e-8))
})

test_that("a lower level nests, and the link scale transforms to the response", {
  skip_on_cran()
  f <- make_pp_one_fixture()
  pp80 <- profile_predict(f$pglm, level = 0.8, verbose = FALSE)
  expect_true(all(pp80$lower >= f$pp$lower - 1e-10 & pp80$upper <= f$pp$upper + 1e-10))
  expect_true(all(pp80$lower <= pp80$lower_conditional + 1e-10))
  link <- profile_predict(f$pglm, type = "link", verbose = FALSE)
  expect_equal(exp(link$lower), f$pp$lower, tolerance = 1e-10)
  expect_equal(exp(link$upper), f$pp$upper, tolerance = 1e-10)
  expect_identical(attr(link, "prediction_contract")$quantity, "linear_predictor")
})

test_that("a supplied profile gives the same limits, and its level must match", {
  skip_on_cran()
  f <- make_pp_one_fixture()
  prof <- profile_sigma(f$pglm, method = "profile", refine = TRUE, verbose = FALSE)
  again <- profile_predict(f$pglm, profile = prof, verbose = FALSE)
  expect_equal(again$lower, f$pp$lower)
  expect_equal(again$upper, f$pp$upper)
  expect_error(profile_predict(f$pglm, profile = prof, level = 0.9, verbose = FALSE),
               "must equal the level")
})

test_that("the refit and analytic backends agree, at fitted rows and new points", {
  skip_on_cran()
  f <- make_pp_one_fixture()
  # Both backends estimate the same scale here, so the limits agree closely.
  expect_equal(f$refit$scale_est$Mean, f$pglm$scale_est$Mean, tolerance = 1e-4)
  pr <- profile_predict(f$refit, verbose = FALSE)
  expect_equal(pr$lower, f$pp$lower, tolerance = 1e-3)
  expect_equal(pr$upper, f$pp$upper, tolerance = 1e-3)
  link <- predict(f$refit, type = "link", se.fit = TRUE, uncertainty = "conditional")
  expect_equal(pr$upper_conditional, exp(unname(link$fit + qnorm(.975) * link$se.fit)),
               tolerance = 1e-8)

  new_a <- profile_predict(f$pglm, f$newdata, f$new_inputs, verbose = FALSE)
  ci <- predict(f$pglm, f$newdata, f$new_inputs, interval = "confidence",
                uncertainty = "conditional")
  expect_identical(rownames(new_a), rownames(f$newdata))
  expect_equal(new_a$lower_conditional, unname(ci$lower), tolerance = 1e-8)
  expect_true(all(new_a$lower <= new_a$lower_conditional + 1e-10 &
                    new_a$upper >= new_a$upper_conditional - 1e-10))
  new_r <- profile_predict(f$refit, f$newdata, f$new_inputs, verbose = FALSE)
  expect_equal(new_r$lower, new_a$lower, tolerance = 1e-3)
})

test_that("the analytic conditional covariance at the estimate matches the fit", {
  skip_on_cran()
  f <- make_pp_one_fixture()
  obj <- f$pglm$profile_fit$contract$objective
  V <- .msr_pp_conditional_vcov(obj, f$pglm$profile_fit$par)
  # The exact X'WX inverse against the stored numerical Hessian.
  expect_equal(unname(V), unname(f$pglm$uncertainty$conditional_vcov), tolerance = 1e-6)
})

test_that("joint_nb2 fits use their dispersion-aware conditional covariance", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  f <- make_pp_one_fixture()
  sim <- sim_dat(alpha = 0.8, beta = 0.6, kernel = "gaussian", sigma = 50,
                 type = "count_nb", n_points = 60, raster_stack = f$hab, max_D = 200,
                 user_seed = 4)
  inputs <- kernel_prep(pts = sim$pts, raster_stack = f$hab, max_D = 200,
                        kernel = "gaussian", bin = TRUE, verbose = FALSE)
  df <- data.frame(y = sim$df$y, inputs$kernel_dat)
  fit <- suppressWarnings(multiScale_optim(MASS::glm.nb(y ~ hab, data = df), inputs,
                                           backend = "joint_nb2", n_cores = 1,
                                           verbose = FALSE))
  obj <- fit$profile_fit$contract$objective
  expect_equal(unname(.msr_pp_conditional_vcov(obj, fit$profile_fit$par)),
               unname(fit$uncertainty$conditional_vcov), tolerance = 1e-10)
  pp <- suppressWarnings(profile_predict(fit, verbose = FALSE))
  ci <- predict(fit, interval = "confidence", uncertainty = "conditional")
  expect_equal(pp$lower_conditional, unname(ci$lower), tolerance = 1e-8)
  expect_true(all(pp$lower <= pp$lower_conditional + 1e-10 &
                    pp$upper >= pp$upper_conditional - 1e-10))
})

test_that("a scale at the search bound is flagged and warns once", {
  skip_on_cran()
  f <- make_pp_one_fixture()
  sim <- sim_dat(alpha = 0.3, beta = 0.8, kernel = "gaussian", sigma = 150,
                 type = "count", n_points = 60, raster_stack = f$hab, max_D = 300,
                 user_seed = 5)
  inputs <- kernel_prep(pts = sim$pts, raster_stack = f$hab, max_D = 60,
                        kernel = "gaussian", bin = TRUE, verbose = FALSE)
  df <- data.frame(y = sim$df$y, inputs$kernel_dat)
  fit <- suppressWarnings(multiScale_optim(glm(y ~ hab, family = poisson(), data = df),
                                           inputs, backend = "profile_glm", n_cores = 1,
                                           verbose = FALSE))
  expect_warning(pp <- profile_predict(fit, verbose = FALSE),
                 "upper bound \\(max_D = 60\\).*Widen max_D")
  open <- attr(pp, "open_at_bound")
  expect_identical(open$covariate, "hab")
  expect_true(open$upper)
  expect_true(any(attr(pp, "vectors")$hab >= 60 * (1 - 1e-6)))
})

test_that("a provider without link-scale standard errors is refused", {
  skip_on_cran()
  skip_if_not_installed("nlme")
  f <- make_pp_one_fixture()
  fit <- suppressWarnings(multiScale_optim(nlme::gls(y ~ hab, data = f$df), f$inputs,
                                           n_cores = NULL, verbose = FALSE))
  expect_error(profile_predict(fit, verbose = FALSE),
               "needs link-scale predictions with standard errors")
})

test_that("hard radii stay at their estimates in a two-covariate model", {
  skip_on_cran()
  f <- refit_spatial_fixture("gaussian", weighted = FALSE)
  fit <- suppressWarnings(suppressMessages(multiScale_optim(f$object$opt_mod, f$inputs,
    par = f$object$optim_results$par, verbose = FALSE, n_cores = NULL)))
  pp <- suppressWarnings(profile_predict(fit, grid_points = 11, verbose = FALSE))
  expect_identical(attr(pp, "conditional_on"), "rough")
  v <- attr(pp, "vectors")
  expect_true(all(v$rough == fit$scale_est["rough", "Mean"]))
  expect_gt(length(unique(v$mean)), 1L)
  expect_named(pp, c("fit", "lower", "upper", "lower_conditional", "upper_conditional",
                     "lower_sigma_mean", "upper_sigma_mean"))
  expect_true(all(pp$lower <= pp$lower_conditional + 1e-10 &
                    pp$upper >= pp$upper_conditional - 1e-10))
  expect_true("hard_radius_uncertainty" %in%
                attr(pp, "prediction_contract")$uncertainty$omitted)
  expect_error(profile_predict(fit, profile = profile_sigma(fit, sigma_values = c(15, 25, 35),
                                                            verbose = FALSE)),
               "method = \"profile\"")
})

test_that("the grid union contains the univariate union and matches a finer grid", {
  skip_on_cran()
  f <- make_pp_two_fixture()
  # Coarse grids keep the test fast; a 13-point axis holds every value of a
  # 7-point axis and of its refinement.
  grid <- suppressWarnings(profile_predict(f$fit, profile = f$prof, grid_points = 7,
                                           verbose = FALSE))
  uni <- suppressWarnings(profile_predict(f$fit, profile = f$prof, scales = "univariate",
                                          verbose = FALSE))
  expect_identical(attr(uni, "parameter_set"), "univariate")
  expect_true(attr(uni, "approximate"))
  expect_false(attr(grid, "approximate"))
  expect_true("joint_scale_region_beyond_univariate_profiles" %in%
                attr(uni, "prediction_contract")$uncertainty$omitted)
  # With the same cutoff, the grid keeps every supported profile vector.
  expect_equal(attr(grid, "cutoff"), attr(uni, "cutoff"))
  expect_true(all(grid$lower <= uni$lower + 1e-10 & grid$upper >= uni$upper + -1e-10))
  # The finer grid holds every value of the coarse grid and of its
  # refinement, so its limits contain them, up to rounding of the grid
  # values, and differ by little.
  fine <- suppressWarnings(profile_predict(f$fit, profile = f$prof, grid_points = 13,
                                           verbose = FALSE))
  width <- grid$upper_conditional - grid$lower_conditional
  expect_true(all(fine$lower <= grid$lower + 1e-6 * width &
                    fine$upper >= grid$upper - 1e-6 * width))
  expect_lt(max((grid$lower - fine$lower) / width), 0.05)
  expect_lt(max((fine$upper - grid$upper) / width), 0.05)
  # Thinning keeps the estimate and gives limits within the full ones.
  thin <- suppressWarnings(profile_predict(f$fit, profile = f$prof, grid_points = 7,
                                           max_vectors = 25, verbose = FALSE))
  expect_equal(nrow(attr(thin, "vectors")), 25L)
  expect_true("estimate" %in% attr(thin, "vectors")$source)
  expect_identical(names(attr(thin, "thinned")), c("retained", "kept"))
  expect_true(all(thin$lower >= grid$lower - 1e-10 & thin$upper <= grid$upper + 1e-10))
})

test_that("swapping two copies of one layer gives the same limits", {
  skip_on_cran()
  rs <- sim_rast(dim = 60, resolution = 10, user_seed = 11)
  two <- c(rs[["cont2"]], rs[["cont2"]])
  names(two) <- c("hab_near", "hab_far")
  sim <- sim_dat(alpha = 0.5, beta = c(0.6, -0.5), kernel = "gaussian",
                 sigma = c(25, 120), type = "count", n_points = 80,
                 raster_stack = two, max_D = 250, user_seed = 7)
  inputs <- kernel_prep(pts = sim$pts, raster_stack = two, max_D = 250,
                        kernel = "gaussian", bin = TRUE, verbose = FALSE)
  df <- data.frame(y = sim$df$y, inputs$kernel_dat)
  uc <- inputs$unit_conv
  fit_ab <- suppressWarnings(multiScale_optim(
    glm(y ~ hab_near + hab_far, family = poisson(), data = df), inputs,
    backend = "profile_glm", par = c(50, 200) / uc, n_cores = 1, verbose = FALSE))
  fit_ba <- suppressWarnings(multiScale_optim(
    glm(y ~ hab_far + hab_near, family = poisson(), data = df), inputs,
    backend = "profile_glm", par = c(200, 50) / uc, n_cores = 1, verbose = FALSE))
  expect_equal(fit_ab$optim_results$value, fit_ba$optim_results$value, tolerance = 1e-6)
  ab <- suppressWarnings(profile_predict(fit_ab, grid_points = 9, verbose = FALSE))
  ba <- suppressWarnings(profile_predict(fit_ba, grid_points = 9, verbose = FALSE))
  # The two labelings differ only through their grid values, so the limits
  # agree to grid resolution.
  width <- ab$upper_conditional - ab$lower_conditional
  expect_equal(ab$fit, ba$fit, tolerance = 1e-6)
  expect_lt(max(abs(ab$lower - ba$lower) / width), 0.05)
  expect_lt(max(abs(ab$upper - ba$upper) / width), 0.05)
})

test_that("parallel workers give the serial limits", {
  skip_on_cran()
  skip_on_covr()
  f <- make_pp_one_fixture()
  # A supplied profile leaves only the grid search to the workers.
  prof <- profile_sigma(f$refit, method = "profile", refine = TRUE, verbose = FALSE)
  serial <- profile_predict(f$refit, profile = prof, verbose = FALSE)
  parallel <- profile_predict(f$refit, profile = prof, n_cores = 2, verbose = FALSE)
  expect_identical(parallel$lower, serial$lower)
  expect_identical(parallel$upper, serial$upper)
  expect_equal(attr(parallel, "vectors"), attr(serial, "vectors"))
})

test_that("three smooth scales use the approximate univariate union", {
  skip_on_cran()
  rs <- sim_rast(dim = 60, resolution = 10, user_seed = 7)
  three <- c(rs[["cont1"]], rs[["cont2"]], rs[["bin1"]])
  names(three) <- c("h1", "h2", "h3")
  sim <- sim_dat(alpha = 0.3, beta = c(0.6, 0.5, 0.4), kernel = "gaussian",
                 sigma = c(40, 80, 120), type = "count", n_points = 100,
                 raster_stack = three, max_D = 250, user_seed = 5)
  inputs <- kernel_prep(pts = sim$pts, raster_stack = three, max_D = 250,
                        kernel = "gaussian", bin = TRUE, verbose = FALSE)
  df <- data.frame(y = sim$df$y, inputs$kernel_dat)
  fit <- suppressWarnings(multiScale_optim(glm(y ~ h1 + h2 + h3, family = poisson(),
                                               data = df),
                                           inputs, backend = "profile_glm", n_cores = 1,
                                           verbose = FALSE))
  expect_error(profile_predict(fit, scales = "grid", verbose = FALSE), "one or two")
  expect_output(pp <- suppressWarnings(profile_predict(fit)), "approximation")
  expect_identical(attr(pp, "parameter_set"), "univariate")
  expect_true(attr(pp, "approximate"))
  expect_true(attr(pp, "prediction_contract")$uncertainty$approximate)
  expect_true(all(pp$lower <= pp$lower_conditional + 1e-10 &
                    pp$upper >= pp$upper_conditional - 1e-10))
})

test_that("raster cells at the survey points reproduce the point limits", {
  skip_on_cran()
  f <- make_pp_raster_fixture()
  map <- profile_predict(f$fit, f$hab, profile = f$prof, grid_points = 11, verbose = FALSE)
  expect_s4_class(map, "SpatRaster")
  expect_identical(names(map), c("fit", "lower", "upper"))
  at <- terra::extract(map, f$pts, ID = FALSE)
  expect_equal(at$fit, f$points$fit, tolerance = 1e-8)
  expect_equal(at$lower, f$points$lower, tolerance = 1e-8)
  expect_equal(at$upper, f$points$upper, tolerance = 1e-8)
  expect_equal(attr(map, "vectors"), attr(f$points, "vectors"))
  expect_identical(attr(map, "prediction_contract")$conditioning[1],
                   "raster_cells_smoothed_at_each_scale_vector")
  # Clamping uses each vector's training range, so this map changes.
  clamped <- profile_predict(f$fit, f$hab, profile = f$prof, grid_points = 11,
                             raster_args = list(clamp = TRUE), verbose = FALSE)
  expect_false(isTRUE(all.equal(terra::values(clamped), terra::values(map))))
  path <- tempfile(fileext = ".tif")
  on.exit(unlink(path), add = TRUE)
  saved <- profile_predict(f$fit, f$hab, profile = f$prof, grid_points = 11,
                           raster_args = list(filename = path), verbose = FALSE)
  expect_true(file.exists(path))
  expect_equal(terra::values(saved), terra::values(map), tolerance = 1e-6)
})

test_that("parallel workers map the serial limits", {
  skip_on_cran()
  skip_on_covr()
  f <- make_pp_raster_fixture()
  serial <- profile_predict(f$fit, f$hab, profile = f$prof, grid_points = 11,
                            verbose = FALSE)
  parallel <- profile_predict(f$fit, f$hab, profile = f$prof, grid_points = 11,
                              n_cores = 2, verbose = FALSE)
  expect_identical(terra::values(parallel), terra::values(serial))
  expect_equal(attr(parallel, "vectors"), attr(serial, "vectors"))
})
