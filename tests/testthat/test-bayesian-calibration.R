# Skipped on CRAN to keep the package check within CRAN's time limit. CI sets
# NOT_CRAN and runs this file.
skip_on_cran()

# Calibration evidence for Bayesian fits (item 3 of the 2026-11-29 literature
# scan). Simulation-based calibration found group-SD and NB2-size intervals
# badly miscalibrated under joint Laplace and uncorrected marginal Laplace, so
# summary() marks them and says so in a message;
# simulate_bayes_prior(return_parameters = TRUE) keeps the true values that
# such a check ranks.

test_that("summary() marks group SDs and the NB2 size of joint and uncorrected marginal Laplace fits", {
  f <- bayesian_scale_fixture()
  # An NB2 model with site effects and annual scales, as in the simulations
  base <- fake_bayesian_draws(prepare_bayesian_fixture(f))
  plain <- summary(base)
  expect_null(plain$group_sd_caution)
  expect_null(plain$dispersion_caution)
  labels <- c(joint_laplace = "Joint Laplace",
              marginal_laplace = "Uncorrected marginal Laplace")
  for (method in names(labels)) {
    fit <- base
    fit$inference_metadata$method <- method
    shown <- expect_message(ans <- summary(fit))
    # Additive: existing elements keep their positions and values, the group
    # SD and dispersion tables keep every row and number, and two elements
    # are appended.
    expect_identical(names(ans), c(names(plain), "group_sd_caution", "dispersion_caution"))
    keep <- setdiff(names(plain), c("group_sd", "dispersion"))
    expect_identical(ans[keep], plain[keep])
    for (nm in c("log_scale_group_sd", "response_group_sd")) {
      expect_identical(ans$group_sd[[nm]][names(plain$group_sd[[nm]])], plain$group_sd[[nm]])
      expect_identical(ans$group_sd[[nm]]$exploratory, rep(TRUE, nrow(plain$group_sd[[nm]])))
    }
    expect_identical(ans$dispersion[names(plain$dispersion)], plain$dispersion)
    expect_identical(ans$dispersion$exploratory, rep(TRUE, nrow(plain$dispersion)))
    expect_match(ans$group_sd_caution, paste0("^", labels[[method]], " intervals for group SDs"))
    expect_match(ans$group_sd_caution,
      "(scale random terms: habitat:year; response random terms: site)", fixed = TRUE)
    expect_match(ans$dispersion_caution,
      paste0("^", labels[[method]], " intervals for the NB2 size"))
    # One message repeats both cautions, one per line.
    expect_identical(conditionMessage(shown),
      paste0(ans$group_sd_caution, "\n", ans$dispersion_caution, "\n"))
  }
  # A Poisson model has no NB2 size to mark.
  pois <- fake_bayesian_draws(prepare_bayesian_fixture(f, family = "poisson"))
  pois$inference_metadata$method <- "joint_laplace"
  shown <- expect_message(ans <- summary(pois))
  expect_null(ans$dispersion)
  expect_null(ans$dispersion_caution)
  expect_identical(conditionMessage(shown), paste0(ans$group_sd_caution, "\n"))
})

test_that("the summary cautions match the wording of the joint Laplace fit warning", {
  f <- bayesian_scale_fixture()
  fit <- fake_bayesian_draws(prepare_bayesian_fixture(f))
  fit$inference_metadata$method <- "joint_laplace"
  shared <- "as exploratory. Use method = \"sample\" (NUTS) for results you report."
  ans <- suppressMessages(summary(fit))
  expect_true(grepl(shared, ans$group_sd_caution, fixed = TRUE))
  expect_true(grepl(shared, ans$dispersion_caution, fixed = TRUE))
  expect_warning(multiScaleR:::.msr_bayes_laplace_group_warning(fit$specification),
                 shared, fixed = TRUE)
})

test_that("summary() leaves sampled, corrected, and group-free fits unchanged", {
  f <- bayesian_scale_fixture()
  base <- fake_bayesian_draws(prepare_bayesian_fixture(f))
  plain <- summary(base)
  for (method in c("nuts", "slice", "importance_corrected")) {
    fit <- base
    fit$inference_metadata$method <- method
    expect_identical(expect_silent(summary(fit)), plain)
  }
  # A model without group SDs has nothing to mark, not even its NB2 size,
  # because the simulations checked the NB2 size only with group SDs.
  shared <- fake_bayesian_draws(multiScale_bayes(count ~ habitat + temp, f$inputs, f$data,
    row_id = "key", method = "prepare"))
  shared$inference_metadata$method <- "joint_laplace"
  ans <- expect_silent(summary(shared))
  expect_identical(ans$family, "nbinom2")
  expect_false(is.null(ans$dispersion))
  expect_null(ans$dispersion$exploratory)
  expect_null(ans$group_sd_caution)
  expect_null(ans$dispersion_caution)
  expect_null(ans$group_sd$log_scale_group_sd)
  expect_null(ans$group_sd$response_group_sd)
})

test_that("fits saved without inference metadata are identified by their records", {
  f <- bayesian_scale_fixture()
  fit <- fake_bayesian_draws(multiScale_bayes(count ~ habitat + temp, f$inputs, f$data,
    scales = list(habitat = ~1 + (1 | year)), row_id = "key", method = "prepare"))
  fit$inference_metadata <- NULL
  expect_null(expect_silent(summary(fit))$group_sd_caution)
  fit$laplace <- list(mode = 0)
  expect_message(ans <- summary(fit), "^Joint Laplace intervals for group SDs")
  expect_true(ans$group_sd$log_scale_group_sd$exploratory)
  expect_null(ans$group_sd$response_group_sd)
  expect_match(ans$group_sd_caution, "(scale random terms: habitat:year)", fixed = TRUE)
  expect_match(ans$dispersion_caution, "^Joint Laplace intervals for the NB2 size")
  fit$laplace <- NULL
  fit$marginal <- list(grid = 0)
  expect_message(ans <- summary(fit), "^Uncorrected marginal Laplace")
  expect_match(ans$group_sd_caution, "^Uncorrected marginal Laplace")
  fit$importance <- list(weights = 1)
  expect_null(expect_silent(summary(fit))$group_sd_caution)
})

test_that("a joint Laplace fit carries the group-SD caution in its summary", {
  skip_on_cran()
  skip_if_not_installed("RTMB")
  example <- readRDS(system.file("extdata", "bayesian-annual-example.rds",
                                 package = "multiScaleR"))
  fit <- suppressWarnings(multiScale_bayes(count ~ habitat + (1 | site), example$inputs,
    example$data, scales = list(habitat = ~1 + (1 | year)), row_id = "site_year",
    family = "poisson", priors = list(scale_median = 250), method = "laplace",
    laplace_draws = 50, seed = 31))
  expect_identical(fit$inference_metadata$method, "joint_laplace")
  expect_message(ans <- summary(fit), "as exploratory", fixed = TRUE)
  expect_true(all(ans$group_sd$log_scale_group_sd$exploratory))
  expect_true(all(ans$group_sd$response_group_sd$exploratory))
  expect_match(ans$group_sd_caution,
    "(scale random terms: habitat:year; response random terms: site)", fixed = TRUE)
  expect_null(ans$dispersion_caution)
})

test_that("simulate_bayes_prior() can return the parameters it simulated from", {
  example <- readRDS(system.file("extdata", "bayesian-annual-example.rds",
                                 package = "multiScaleR"))
  prepared <- multiScale_bayes(count ~ habitat, example$inputs, example$data,
    row_id = "site_year", family = "poisson",
    priors = list(scale_median = 250, beta_sd = 1), method = "prepare")
  a <- simulate_bayes_prior(prepared, nsim = 3, seed = 11)
  b <- simulate_bayes_prior(prepared, nsim = 3, seed = 11, return_parameters = TRUE)
  # Keeping the parameters must not change the simulated data.
  expect_identical(a$responses, b$responses)
  expect_identical(b[names(a)], a)
  expect_identical(names(b), c(names(a), "parameters"))
  expect_null(a$parameters)
  expect_identical(names(b$parameters), names(b$responses))
  # Recomputing the means from the returned parameters reproduces them.
  spec <- prepared$specification
  for (j in seq_along(b$parameters)) {
    eta <- multiScaleR:::.msr_bayes_components(spec, b$parameters[[j]])$eta
    expect_equal(unname(exp(eta)), b$means[[j]])
  }
})

test_that("returned parameters follow the fit's layout and reproduce group scales", {
  f <- bayesian_scale_fixture(n_site = 4, n_year = 3)
  p <- prepare_bayesian_fixture(f)
  rng <- .Random.seed
  a <- simulate_bayes_prior(p, nsim = 4, seed = 637, return_parameters = TRUE)
  expect_identical(.Random.seed, rng)
  spec <- p$specification
  sm <- spec$scales$habitat
  for (j in seq_along(a$parameters)) {
    par <- a$parameters[[j]]
    expect_identical(names(par), names(p$parameters))
    expect_identical(lengths(par), lengths(p$parameters))
    log_s <- multiScaleR:::.msr_bayes_log_scale(sm, par)[sm$representatives] +
      log(spec$unit_conv)
    expect_equal(unname(a$log_scales$habitat[, j]), unname(log_s))
    expect_equal(unname(exp(multiScaleR:::.msr_bayes_components(spec, par)$eta)), a$means[[j]])
  }
  expect_error(simulate_bayes_prior(p, nsim = 1, return_parameters = NA), "return_parameters")
  expect_error(simulate_bayes_prior(p, nsim = 1, return_parameters = "yes"), "return_parameters")
})
