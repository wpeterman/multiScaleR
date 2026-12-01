# Regression tests for the start of slice chains in count models. Chains used
# to start the response coefficients near zero. With a strong effect, that
# start lies far out in the tail of the conditional Gaussian reference, and the
# elliptical slice update almost never moved the coefficients back toward the
# posterior. Simulation-based calibration found the defect with Poisson counts.

# Poisson counts on the bundled five-year design (100 site-years), simulated
# with a strong habitat effect (coefficient 1.4) at sigma = 400 m.
slice_start_data <- function() {
  example <- readRDS(system.file("extdata", "bayesian-annual-example.rds",
                                 package = "multiScaleR"))
  priors <- list(scale_median = 250, beta_sd = 1)
  prepare <- function(dat) multiScale_bayes(count ~ habitat, example$inputs, dat,
    row_id = "site_year", family = "poisson", priors = priors, method = "prepare")
  spec <- prepare(example$data)$specification
  truth <- spec$parameters
  truth$beta <- c(0.5, 1.4)
  truth$scale_beta <- log(400 / spec$unit_conv)
  eta <- .msr_bayes_components(spec, truth)$eta
  set.seed(20261201)
  dat <- example$data
  dat$count <- stats::rpois(length(eta), exp(eta))   # rows follow the data rows
  list(inputs = example$inputs, data = dat, priors = priors,
       spec = prepare(dat)$specification, truth = truth)
}

test_that("slice chains start count coefficients near their conditional posterior", {
  d <- slice_start_data()
  spec <- d$spec
  # Start the scale at its true value, so the coefficients' conditional
  # posterior lies near their true values from the first sweep.
  spec$parameters$scale_beta <- d$truth$scale_beta
  set.seed(7)
  draws <- .msr_bayes_slice_chain(spec, iter = 3L, warmup = 0L,
                                  shared = .msr_bayes_slice_shared_bins(spec))
  # Column 2 is the habitat coefficient. Started near zero, it stayed more
  # than 1.1 below the truth; a drawn start lies within about 0.6 of it.
  expect_true(all(abs(draws[, 2L] - d$truth$beta[2L]) < 0.8))
})

test_that("every slice chain reaches a strong count effect", {
  skip_on_cran()   # 800 sampler sweeps
  d <- slice_start_data()
  fit <- suppressWarnings(multiScale_bayes(count ~ habitat, d$inputs, d$data,
    row_id = "site_year", family = "poisson", priors = d$priors,
    method = "slice", chains = 2L, iter = 400L, seed = 101L))
  chain_means <- apply(fit$chains[, , "beta[2]"], 2L, mean)
  # Before the fix both chains averaged about 0.1 against a true 1.4.
  expect_true(all(abs(chain_means - d$truth$beta[2L]) < 0.5))
})
