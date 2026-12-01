# Community models with species-specific scales. multiScale_bayes() fits
#   log sigma_s = a + b * trait_s + tau * z_s,  z_s ~ N(0, 1)
# to stacked data with one row per species and site, where every row of a
# site points at the same prepared landscape through row_id. These tests pin
# down that layout, the shortened group labels of posterior_scales(), and the
# warning that joint Laplace gives for scale random intercepts.

# Small stacked community on a simulated landscape. Every species is surveyed
# at the same sites, so the row ID (the site) repeats across species.
community_fixture <- function(S = 6, N = 60, a = log(100), b = 0.5, tau = 0.3,
                              seed = 42) {
  hab <- sim_rast(dim = 60, resolution = 20, user_seed = seed)
  hab <- 0.5 * hab[["cont1"]] + 0.5 * hab[["cont2"]]
  names(hab) <- "hab"
  set.seed(seed)
  xy <- data.frame(x = runif(N, 250, 950), y = runif(N, 250, 950))
  rownames(xy) <- paste0("site", seq_len(N))
  pts <- terra::vect(xy, geom = c("x", "y"))
  inputs <- kernel_prep(pts = pts, raster_stack = hab, max_D = 600,
                        kernel = "gaussian", bin = TRUE, nbins = 48,
                        verbose = FALSE)
  trait <- as.numeric(scale(rnorm(S)))
  log_sigma <- a + b * trait + rnorm(S, 0, tau)
  ids <- as.character(inputs$binned$point_ids)
  sp <- sprintf("sp%02d", seq_len(S))
  dat <- data.frame(site = rep(ids, S), species = factor(rep(sp, each = N), levels = sp),
                    trait = rep(trait, each = N), y = 0)
  list(inputs = inputs, dat = dat, trait = trait, log_sigma = log_sigma,
       species = sp, S = S, N = N)
}

# Binned Gaussian kernel mean at one sigma (map units) for every prepared
# point, computed independently of the package's evaluator.
binned_kernel <- function(inputs, sigma) {
  b <- inputs$binned
  w <- exp(-b$bin_rep^2 / (2 * (sigma / inputs$unit_conv)^2))
  drop(b$vsum$hab %*% w) / drop(b$csum$hab %*% w)
}

# Poisson counts for every species at its own scale, with a standardized
# habitat effect of 0.5 to 0.8 and a mean count of 0.5 to 3.
community_counts <- function(fx, seed) {
  set.seed(seed)
  alpha <- runif(fx$S, log(0.5), log(3))
  beta <- runif(fx$S, 0.5, 0.8)
  for (k in seq_len(fx$S)) {
    x <- binned_kernel(fx$inputs, exp(fx$log_sigma[k]))
    z <- (x - mean(x)) / sd(x)
    fx$dat$y[fx$dat$species == fx$species[k]] <- rpois(fx$N, exp(alpha[k] + beta[k] * z))
  }
  fx
}

prepare_community <- function(fx, scale_formula = ~ trait + (1 | species)) {
  multiScale_bayes(y ~ 0 + species + species:hab, fx$inputs, fx$dat,
    scales = list(hab = scale_formula), family = "poisson",
    row_id = "site", priors = list(scale_median = 100), method = "prepare")
}

test_that("a stacked community model prepares with one scale per species", {
  fx <- community_fixture()
  spec <- prepare_community(fx)$specification
  # Parameter layout: S intercepts and S slopes; a and b on log sigma; one
  # latent value per species; one residual SD of log sigma.
  expect_length(spec$parameters$beta, 2 * fx$S)
  expect_length(spec$parameters$scale_beta, 2)
  expect_length(spec$parameters$scale_z, fx$S)
  expect_length(spec$parameters$log_scale_sd, 1)
  expect_identical(spec$scales$hab$distance_location, c(TRUE, FALSE))
  # Every species reads the same prepared site landscapes, and each row keeps
  # its own site ID.
  expect_identical(spec$rows, rep(seq_len(fx$N), fx$S))
  expect_identical(spec$observation_ids, as.character(fx$dat$site))
  # One reported scale label per species, with the trait at three
  # significant digits.
  expect_identical(spec$scales$hab$representatives,
    as.integer((seq_len(fx$S) - 1) * fx$N + 1))
  expect_identical(spec$scales$hab$labels,
    paste0("trait=", vapply(fx$trait, format, "", digits = 3), ", species=", fx$species))
})

test_that("each stacked row is smoothed at its own species scale", {
  fx <- community_fixture()
  spec <- prepare_community(fx)$specification
  sigma <- exp(fx$log_sigma)
  log_s <- log(sigma[as.integer(fx$dat$species)] / spec$unit_conv)
  internal <- multiScaleR:::.msr_bayes_kernel_value(spec, "hab", log_s)
  raw <- internal * spec$spread[["hab"]] + spec$center[["hab"]]
  direct <- unlist(lapply(sigma, function(s) binned_kernel(fx$inputs, s)))
  expect_equal(raw, direct, tolerance = 1e-10)
})

test_that("no-pooling and exchangeable scale formulas prepare as expected", {
  fx <- community_fixture()
  sep <- prepare_community(fx, ~ 0 + species)$specification
  expect_length(sep$parameters$scale_beta, fx$S)
  expect_true(all(sep$scales$hab$distance_location))
  expect_length(sep$parameters$log_scale_sd, 0)
  expect_identical(sep$scales$hab$labels, paste0("species=", fx$species))
  exch <- prepare_community(fx, ~ 1 + (1 | species))$specification
  expect_length(exch$parameters$scale_beta, 1)
  expect_length(exch$parameters$scale_z, fx$S)
})

test_that("random trait slopes on log sigma are refused", {
  fx <- community_fixture()
  expect_error(prepare_community(fx, ~ trait + (trait | species)),
    "additive random intercepts")
})

test_that("group labels shorten numeric values without merging groups", {
  values <- multiScaleR:::.msr_scale_label_values
  expect_identical(values(c(-0.671007556254786, 2013, 0.5, 2013)),
    c("-0.671", "2013", "0.5", "2013"))
  # Values that three digits would show alike keep enough digits to differ.
  expect_identical(values(c(0.1234, 0.1235, 0.1234)), c("0.1234", "0.1235", "0.1234"))
  expect_identical(values(c(1 / 3, 1 / 3 + 1e-12)), c("0.333333333333", "0.333333333334"))
  expect_identical(values(c(1 / 3, 1 / 3 + 1e-15)),
    c("0.333333333333333", "0.333333333333334"))
  # Values that as.character() prints alike were already one group.
  expect_identical(values(c(0.3, 0.1 + 0.2)), c("0.3", "0.3"))
  expect_identical(values(c(NA, 1.23456)), c("NA", "1.23"))
  expect_identical(values(c(3L, 12L)), c("3", "12"))
  expect_identical(values(factor(c("b", "a"))), c("b", "a"))
  expect_identical(values(c(TRUE, FALSE)), c("TRUE", "FALSE"))

  labels <- multiScaleR:::.msr_scale_group_labels
  d <- data.frame(trait = c(0.123456, 0.123456, -1.5), species = c("a", "a", "b"))
  expect_identical(labels(d, c("trait", "species")),
    c("trait=0.123, species=a", "trait=0.123, species=a", "trait=-1.5, species=b"))
  expect_identical(labels(d, character()), rep("shared", 3L))

  # Rows that differ only beyond three digits remain separate groups, and
  # prediction labels follow the same rule.
  fx <- community_fixture()
  fx$dat$trait[fx$dat$species == "sp02"] <- fx$trait[1] + 1e-6
  spec <- prepare_community(fx)$specification
  expect_length(spec$scales$hab$representatives, fx$S)
  expect_false(anyDuplicated(spec$scales$hab$labels) > 0L)
  new_sp <- data.frame(trait = c(-0.671007556254786, 1.2345678), species = c("new1", "new2"))
  mapped <- multiScaleR:::.msr_bayes_prediction_scales(spec, new_sp, "sample")
  expect_identical(mapped$spec$scales$hab$labels,
    c("trait=-0.671, species=new1", "trait=1.23, species=new2"))
})

test_that("joint Laplace warns about scale random intercepts", {
  fx <- community_fixture()
  warn <- multiScaleR:::.msr_bayes_laplace_group_warning
  expect_warning(warn(prepare_community(fx)$specification),
    "scale random terms: hab:species)", fixed = TRUE)
  expect_no_warning(warn(prepare_community(fx, ~ trait)$specification))
  expect_no_warning(warn(prepare_community(fx, ~ 0 + species)$specification))

  skip_on_cran()
  skip_if_not_installed("RTMB")
  fx <- community_counts(fx, seed = 5)
  args <- list(y ~ 0 + species + species:hab, fx$inputs, fx$dat,
    scales = list(hab = ~ trait + (1 | species)), family = "poisson",
    row_id = "site", priors = list(scale_median = 100), method = "laplace",
    laplace_draws = 50, seed = 4)
  expect_warning(fit <- do.call(multiScale_bayes, args), "NUTS", fixed = TRUE)
  # The warning leaves the fit unchanged.
  local_mocked_bindings(.msr_bayes_laplace_group_warning = function(spec) invisible(NULL),
    .package = "multiScaleR")
  quiet <- do.call(multiScale_bayes, args)
  expect_identical(fit[setdiff(names(fit), "call")], quiet[setdiff(names(quiet), "call")])
})

test_that("the stored community example supports the vignette's calls", {
  cache <- readRDS(system.file("extdata", "cache-bayesian-community.rds",
                               package = "multiScaleR"))
  fit <- cache$fit
  # The stored fit keeps no stanfit or binned kernel values.
  expect_null(fit$sampler)
  expect_null(fit$specification$V)
  expect_identical(fit$specification$observation_ids, as.character(cache$data$site))
  expect_true(fit$diagnostics$passed)
  ps <- posterior_scales(fit)
  expect_identical(ps$group, paste0("trait=", vapply(cache$truth$trait, format, "", digits = 3),
                                    ", species=", cache$truth$species))
  new_sp <- data.frame(trait = c(-1, 0, 1), species = c("new1", "new2", "new3"))
  pred <- predict_scales(fit, new_sp, new_levels = "sample", seed = 11, draws = 200)
  expect_identical(pred$distribution, rep("new_group_predictive", 3L))
  expect_true(all(pred$lower < pred$median & pred$median < pred$upper))
  prep <- multiScale_bayes(count ~ 0 + species + species:hab, cache$inputs, cache$data,
    scales = list(hab = ~ trait + (1 | species)), row_id = "site", family = "poisson",
    priors = list(scale_median = 100), method = "prepare")
  expect_equal(prep$specification$center, fit$specification$center)
  expect_equal(prep$specification$spread, fit$specification$spread)
})

test_that("a community fit recovers a strong trait effect (marginal Laplace)", {
  skip_on_cran()
  skip_if_not_installed("RTMB")
  fx <- community_counts(community_fixture(S = 8, N = 80, b = 0.6, tau = 0.25, seed = 7),
    seed = 8)
  fit <- multiScale_bayes(y ~ 0 + species + species:hab, fx$inputs, fx$dat,
    scales = list(hab = ~ trait + (1 | species)), family = "poisson",
    row_id = "site", priors = list(scale_median = 100), method = "marginal",
    seed = 3)
  sm <- summary(fit)
  sc <- sm$scale_coefficients$hab
  expect_identical(sc$coefficient, c("(Intercept)", "trait"))
  expect_identical(nrow(sm$group_sd$log_scale_group_sd), 1L)
  expect_identical(sm$group_sd$log_scale_group_sd$term, "hab:species")
  ps <- posterior_scales(fit)
  expect_equal(nrow(ps), fx$S)
  expect_true(all(grepl("^trait=-?[0-9.]{1,6}, species=sp0[1-8]$", ps$group)))
  # The trait slope is positive and its interval contains the true value.
  b_row <- sc[sc$coefficient == "trait", ]
  expect_gt(b_row$median, 0)
  expect_true(b_row$lower <= 0.6 && 0.6 <= b_row$upper)
})
