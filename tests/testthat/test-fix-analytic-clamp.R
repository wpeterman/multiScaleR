# The analytic backends (profile_glm, joint_nb2) keep the starting model's
# call, which names the caller's data with the kernel covariates at the
# kernel_prep() starting sigma. Data recovery through that call gave
# kernel_scale.raster(clamp = TRUE) the starting range instead of the range the
# model was fitted to, so the clamp cut into the fitted range on one side and
# never capped the other. Effect-curve ranges (plot_marginal_effects()) used
# the same recovered data.

skip_if_not_installed("MASS")

analytic_clamp_fixture <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    rs <- terra::subset(sim_rast(dim = 60, resolution = 10, user_seed = 7), "cont1")
    sim <- suppressWarnings(sim_dat(alpha = 0.5, beta = 0.8, kernel = "gaussian",
                                    sigma = 40, type = "count_nb", n_points = 60,
                                    raster_stack = rs, max_D = 250, user_seed = 7))
    # Start the search far from the simulated scale, as a user who keeps the
    # kernel_prep() starting values in the data would, so the starting and the
    # fitted covariates have different ranges.
    inputs <- kernel_prep(sim$pts, rs, max_D = 250, kernel = "gaussian",
                          sigma = 150, verbose = FALSE)
    dat <- data.frame(y = sim$df$y, cont1 = inputs$kernel_dat$cont1,
                      row.names = rownames(inputs$kernel_dat))
    start_pois <- glm(y ~ cont1, family = poisson(), data = dat)
    start_nb <- suppressWarnings(MASS::glm.nb(y ~ cont1, data = dat))
    fits <- list(
      profile_glm = suppressWarnings(multiScale_optim(start_pois, inputs,
        backend = "profile_glm", n_cores = 1, verbose = FALSE)),
      joint_nb2 = suppressWarnings(multiScale_optim(start_nb, inputs,
        backend = "joint_nb2", verbose = FALSE)))
    # The refit backend never had the bug. Its fit, the costliest here, is the
    # control of one test and runs off CRAN.
    if (!on_cran())
      fits$refit <- suppressWarnings(multiScale_optim(start_nb, inputs, n_cores = 1,
                                                      verbose = FALSE))
    cache <<- list(rs = rs, dat = dat, inputs = inputs, fits = fits)
    cache
  }
})

test_that("clamp limits are the fitted-scale range on every backend", {
  fix <- analytic_clamp_fixture()
  # The starting and fitted ranges differ, so the test separates them.
  expect_false(isTRUE(all.equal(range(fix$dat$cont1),
                                range(fix$fits$profile_glm$opt_mod$model$cont1))))
  # Raw values far beyond the surveyed range on both sides, so the smoothed,
  # standardized raster reaches both clamping limits.
  r <- fix$rs
  terra::values(r) <- rep(c(-1e4, 1e4), each = terra::ncell(r) / 2)
  for (backend in names(fix$fits)) {
    fit <- fix$fits[[backend]]
    out <- kernel_scale.raster(r, multiScaleR = fit, scale_center = TRUE,
                               clamp = TRUE, verbose = FALSE)
    expect_equal(range(terra::values(out[["cont1"]], mat = FALSE), na.rm = TRUE),
                 range(fit$opt_mod$model$cont1), tolerance = 1e-10, info = backend)
  }
})

test_that("recovered model data hold the fitted covariates for analytic fits", {
  fix <- analytic_clamp_fixture()
  for (backend in c("profile_glm", "joint_nb2")) {
    mod <- fix$fits[[backend]]$opt_mod
    recovered <- multiScaleR:::.model_data(mod, effects = "all")
    frame <- mod$model
    expect_equal(recovered$cont1[match(rownames(frame), rownames(recovered))],
                 frame$cont1, info = backend)
    # Columns that are not kernel covariates keep their recovered values.
    expect_equal(recovered$y, fix$dat$y, info = backend)
  }
})

test_that("fits saved before the fix take the fitted values from their model frame", {
  fix <- analytic_clamp_fixture()
  legacy <- fix$fits$profile_glm
  attr(legacy$opt_mod, "msr_kernel_data") <- NULL
  recovered <- multiScaleR:::.model_data(legacy$opt_mod, effects = "all")
  expect_equal(recovered$cont1, legacy$opt_mod$model$cont1)
  r <- fix$rs
  terra::values(r) <- rep(c(-1e4, 1e4), each = terra::ncell(r) / 2)
  out <- kernel_scale.raster(r, multiScaleR = legacy, scale_center = TRUE,
                             clamp = TRUE, verbose = FALSE)
  expect_equal(range(terra::values(out[["cont1"]], mat = FALSE), na.rm = TRUE),
               range(legacy$opt_mod$model$cont1), tolerance = 1e-10)
})

test_that("unaligned recovered rows fall back to NULL, never the starting values", {
  fix <- analytic_clamp_fixture()
  mod <- fix$fits$profile_glm$opt_mod
  # Same rows under other names align by position.
  renamed <- fix$dat
  rownames(renamed) <- paste0("row", seq_len(nrow(renamed)))
  expect_equal(multiScaleR:::.msr_fitted_kernel_data(mod, renamed)$cont1,
               mod$model$cont1)
  # Fewer rows under other names cannot be aligned.
  expect_null(multiScaleR:::.msr_fitted_kernel_data(mod, renamed[-1L, , drop = FALSE]))
  # Models without stored kernel values pass their data through unchanged.
  plain <- glm(y ~ cont1, family = poisson(), data = fix$dat)
  expect_identical(multiScaleR:::.msr_fitted_kernel_data(plain, fix$dat), fix$dat)
})
