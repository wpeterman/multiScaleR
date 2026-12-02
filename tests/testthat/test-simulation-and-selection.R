test_that("simulation helpers return expected structures", {
  fix <- make_simulation_fixture()

  expect_true(inherits(fix$rs, "SpatRaster"))
  expect_equal(names(fix$rs), c("bin1", "bin2", "cont1", "cont2"))

  rs_vals <- terra::values(fix$rs, mat = FALSE)
  expect_gte(min(rs_vals, na.rm = TRUE), 0)
  expect_lte(max(rs_vals, na.rm = TRUE), 1)

  expect_equal(names(fix$sim), c("obs", "df", "pts"))
  expect_equal(dim(fix$sim$df), c(15, 3))
  expect_false(anyNA(fix$sim$df))

  expect_equal(names(fix$sim_umf), c("y", "df", "pts"))
  expect_equal(dim(fix$sim_umf$y), c(15, 4))
  expect_false(anyNA(fix$sim_umf$y))
  expect_false(anyNA(fix$sim_umf$df))
})

test_that("expected public helpers remain exported", {
  expected_exports <- c(
    "aic_tab",
    "bic_tab",
    "check_bayes_setup",
    "cross_validate",
    "cross_validate_glm",
    "cross_validate_field",
    "cross_validate_clogit",
    "cross_validate_mixed",
    "cross_validate_bayes",
    "cv_tab",
    "grouped_cv_folds",
    "spatial_cv_folds",
    "select_cv",
    "diagnose_bayes_probabilities",
    "diagnose_bayes_laplace",
    "diagnose_bayes_scales",
    "diagnostics",
    "estimate_multiscale_ram",
    "footprint_sd",
    "kernel_dist",
    "kernel_prep",
    "kernel_prep_by_group",
    "kernel_scale.raster",
    "kernel_shape_check",
    "kernel_var",
    "make_gdr_refitter",
    "landscape_var",
    "msr_vars",
    "multiScale_bayes",
    "multiScale_joint",
    "multiScale_optim",
    "plot_kernel",
    "plot_marginal_effects",
    "posterior_scales",
    "predict_gdistremoval",
    "predict_scales",
    "prepare_gdr_histories",
    "prepare_gdr_intervals",
    "expand_gdr_intervals",
    "gdr_start_values",
    "fit_gdr_response_field",
    "prepare_prediction",
    "prepare_unmarked_data",
    "prepare_unmarked_data",
    "profile_predict",
    "profile_sigma",
    "profile_sigma_pair",
    "response_field_geometry",
    "scale_information",
    "scale_inference",
    "sim_dat",
    "sim_dat_gdr",
    "sim_dat_unmarked",
    "sim_rast",
    "simulate_bayes_prior",
    "simulate_gdistremoval",
    "surface_var",
    "validate_unmarked_data"
  )

  # Explicit reviewed S4 class/method exports and their native generics.
  # vcov() on a fit dispatches through the registered S3 method, which is
  # no longer exported by name (0.7.37).
  expected_S4_exports <- c(
    ".__C__unmarkedFitGDRField",
    ".__T__confint:stats",
    ".__T__predict:stats",
    ".__T__profile:stats",
    ".__T__ranef:unmarked",
    ".__T__simulate:stats",
    ".__T__update:stats",
    ".__T__vcov:stats",
    "confint",
    "predict",
    "profile",
    "ranef",
    "simulate",
    "update",
    "vcov"
  )
  expect_setequal(getNamespaceExports("multiScaleR"), c(expected_exports, expected_S4_exports))
  # Un-exported in 0.7.37. The functions remain inside the package.
  expect_false(any(c("audit_gdr_integration", "score_simulation", "vcov.multiScaleR") %in%
                     getNamespaceExports("multiScaleR")))
  expect_true(is.function(utils::getS3method("vcov", "multiScaleR")))
})

test_that("aic_tab and bic_tab compare optimized and standard models", {
  fix <- make_core_fixture()

  aic_res <- aic_tab(list(fix$opt, fix$plain_mod))
  bic_res <- bic_tab(list(fix$opt, fix$plain_mod))

  expect_s3_class(aic_res, "aictab")
  expect_s3_class(bic_res, "bictab")
  expect_equal(nrow(aic_res), 2)
  expect_equal(nrow(bic_res), 2)
})

test_that("aic_tab and bic_tab count one optimized parameter per spatial term", {
  fix <- make_core_fixture()

  opt_multi <- fix$opt
  opt_multi$scale_est <- data.frame(
    Mean = c(40, 80),
    SE = c(1, 1),
    row.names = c("cont1", "site")
  )

  expected_k <- nrow(insight::get_parameters(opt_multi$opt_mod)) +
    nrow(opt_multi$scale_est)

  aic_res <- aic_tab(
    list(opt_multi, fix$plain_mod),
    AICc = FALSE,
    mod_names = c("multi", "plain")
  )
  bic_res <- bic_tab(
    list(opt_multi, fix$plain_mod),
    mod_names = c("multi", "plain")
  )

  expect_equal(aic_res$K[aic_res$Modnames == "multi"], expected_k)
  expect_equal(bic_res$K[bic_res$Modnames == "multi"], expected_k)
})

test_that("aic_tab rejects models fitted to different sample sizes", {
  fix <- make_core_fixture()
  smaller_mod <- glm(y ~ site, family = poisson(), data = fix$df[-1, ])

  expect_error(
    aic_tab(list(fix$opt, smaller_mod)),
    "different number of sample locations"
  )
})

test_that("aic_tab and bic_tab reject models fit to different observation sets", {
  fix <- make_core_fixture()
  mod_a <- glm(y ~ site, family = poisson(), data = fix$df[-1, ])
  mod_b <- glm(y ~ site, family = poisson(), data = fix$df[-nrow(fix$df), ])

  expect_error(
    aic_tab(list(mod_a, mod_b)),
    "different observation sets"
  )
  expect_error(
    bic_tab(list(mod_a, mod_b)),
    "different observation sets"
  )
})
