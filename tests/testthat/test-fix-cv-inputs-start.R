# Two cross_validate() fixes.
# 1. With spatial inputs, the NB2 starting GLM only seeds the scale search at
#    the kernel_prep() sigma. A MASS::glm.nb() theta warning there failed the
#    fold at stage "initial_glm", although the fitted training model passed.
# 2. A fitted model's stored inputs (`fit$kernel_inputs`) were refused with a
#    message that did not say what to supply. The fit itself now works.

skip_if_not_installed("MASS")

cv_start_fixture <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    rs <- terra::subset(sim_rast(dim = 60, resolution = 10, user_seed = 7), "cont1")
    # Poisson counts: glm.nb() estimates a very large theta and, in the first
    # fold, stops at its iteration limit.
    sim <- suppressWarnings(sim_dat(alpha = 0.5, beta = 0.8, kernel = "gaussian",
                                    sigma = 40, type = "count", n_points = 60,
                                    raster_stack = rs, max_D = 250, user_seed = 1))
    inputs <- kernel_prep(sim$pts, rs, max_D = 250, kernel = "gaussian",
                          sigma = 150, verbose = FALSE)
    ids <- rownames(inputs$kernel_dat)
    dat <- data.frame(y = sim$df$y, row.names = ids)
    start_dat <- data.frame(dat, cont1 = inputs$kernel_dat$cont1)
    folds <- grouped_cv_folds(rep(letters[1:6], each = 10), 3, ids)
    cache <<- list(inputs = inputs, dat = dat, start_dat = start_dat, folds = folds)
    cache
  }
})

test_that("a theta warning in the starting GLM does not fail a spatial NB2 fold", {
  fix <- cv_start_fixture()
  cv <- suppressWarnings(cross_validate(y ~ cont1, data = fix$dat,
    kernel_inputs = fix$inputs, folds = fix$folds, family = "nbinom2"))
  warned <- vapply(cv$diagnostics, function(d) length(d$initial_glm$th.warn) > 0, NA)
  expect_true(cv$complete)
  skip_if_not(any(warned), "glm.nb() converged in every fold on this platform.")
  for (fold in names(warned)[warned]) {
    expect_null(cv$training[[fold]]$initial_distribution)
    expect_null(cv$diagnostics[[fold]]$fitted_glm$th.warn)
    expect_true(is.finite(cv$distribution[[fold]]$theta))
  }
  for (fold in names(warned)[!warned])
    expect_type(cv$training[[fold]]$initial_distribution, "list")
})

test_that("without spatial inputs the training GLM check stays strict and names the problem", {
  fix <- cv_start_fixture()
  cv <- suppressWarnings(cross_validate_glm(y ~ cont1, data = fix$start_dat,
                                            folds = fix$folds, family = "nbinom2"))
  failed <- names(cv$errors)[lengths(cv$errors) > 0]
  skip_if_not(length(failed) > 0, "glm.nb() converged in every fold on this platform.")
  expect_false(cv$complete)
  err <- cv$errors[[failed[1]]]
  expect_identical(err$stage, "initial_glm")
  expect_match(err$message, "MASS::glm.nb() warned while estimating theta (", fixed = TRUE)
  # Only the failed conditions are named, not the whole list.
  expect_false(grepl("`subset`", err$message, fixed = TRUE))
  expect_false(grepl("`offset =`", err$message, fixed = TRUE))
})

test_that("cross_validate() reuses the inputs stored in a fitted model", {
  fix <- cv_start_fixture()
  start <- glm(y ~ cont1, family = poisson(), data = fix$start_dat)
  fit <- multiScale_optim(start, fix$inputs, backend = "profile_glm",
                          n_cores = 1, verbose = FALSE)
  # The restored inputs equal the kernel_prep() output, element order included.
  expect_identical(multiScaleR:::.msr_cv_kernel_inputs(fit), fix$inputs)
  from_fit <- cross_validate(y ~ cont1, data = fix$dat, kernel_inputs = fit,
                             folds = fix$folds, family = "poisson")
  expect_true(from_fit$complete)
  # The inputs are identical, so CV from the kernel_prep() output repeats this
  # run; the comparison runs off CRAN.
  skip_on_cran()
  from_prep <- cross_validate(y ~ cont1, data = fix$dat, kernel_inputs = fix$inputs,
                              folds = fix$folds, family = "poisson")
  expect_identical(from_fit$summary, from_prep$summary)
})

test_that("the stored list alone is refused with the remedy, in every CV function", {
  fix <- cv_start_fixture()
  start <- glm(y ~ cont1, family = poisson(), data = fix$start_dat)
  fit <- multiScale_optim(start, fix$inputs, backend = "profile_glm",
                          n_cores = 1, verbose = FALSE)
  remedy <- "Pass the fitted model itself (`kernel_inputs = fit`)"
  for (family in c("poisson", "nbinom2"))
    expect_error(cross_validate(y ~ cont1, data = fix$dat,
                                kernel_inputs = fit$kernel_inputs,
                                folds = fix$folds, family = family),
                 remedy, fixed = TRUE)
  # Each function converts its inputs before any other check.
  expect_error(cross_validate_mixed(y ~ cont1 + (1 | g), data = fix$dat,
                                    folds = fix$folds, kernel_inputs = fit$kernel_inputs),
               remedy, fixed = TRUE)
  expect_error(cross_validate_field(y ~ cont1, data = fix$dat, coords = NULL,
                                    folds = fix$folds, audit_dir = tempdir(),
                                    kernel_inputs = fit$kernel_inputs),
               remedy, fixed = TRUE)
  skip_if_not_installed("survival")
  expect_error(cross_validate_clogit(y ~ cont1 + strata(g), data = fix$dat,
                                     folds = fix$folds, kernel_inputs = fit$kernel_inputs),
               remedy, fixed = TRUE)
})
