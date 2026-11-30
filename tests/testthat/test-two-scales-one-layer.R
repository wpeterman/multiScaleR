# One raster layer entered twice, so each copy gets its own scale of effect.
# These tests back the workflow in vignette v09 ("Test two scales for one
# layer"): identical copies need distinct starting scales, the joint
# likelihood of the two scales is a mirror image across the diagonal, and a
# single scale can fall below the joint cutoff.

# Counts that rise with habB near each point (true sigma 25 m) and fall with
# it at a broader scale (true sigma 120 m). Same construction and seeds as v09.
make_two_scale_fixture <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    rs <- sim_rast(dim = 120, resolution = 10, user_seed = 11)
    mix <- 0.6 * rs[["cont2"]] + 0.4 * rs[["cont1"]]
    mm <- terra::minmax(mix)
    hab <- (mix - mm[1]) / (mm[2] - mm[1])
    two <- c(hab, hab)
    names(two) <- c("hab_near", "hab_far")
    sim <- sim_dat(alpha = 0.5, beta = c(0.6, -0.5), kernel = "gaussian",
                   sigma = c(25, 120), type = "count", n_points = 150,
                   raster_stack = two, max_D = 500, user_seed = 7)
    # Distinct starting scales so the two starting columns differ
    inputs <- kernel_prep(pts = sim$pts, raster_stack = two, max_D = 500,
                          kernel = "gaussian", sigma = c(50, 200), bin = TRUE,
                          verbose = FALSE)
    df <- data.frame(y = sim$df$y, inputs$kernel_dat)
    start <- glm(y ~ hab_near + hab_far, family = poisson(), data = df)
    fit <- suppressWarnings(multiScale_optim(start, inputs, backend = "profile_glm",
                                             par = c(50, 200) / 500,
                                             n_cores = 1, verbose = FALSE))
    # The same model with one copy of the layer
    inputs_1 <- kernel_prep(pts = sim$pts, raster_stack = two[["hab_near"]],
                            max_D = 500, kernel = "gaussian", bin = TRUE,
                            verbose = FALSE)
    df_1 <- data.frame(y = sim$df$y, inputs_1$kernel_dat)
    start_1 <- glm(y ~ hab_near, family = poisson(), data = df_1)
    fit_1 <- suppressWarnings(multiScale_optim(start_1, inputs_1, backend = "profile_glm",
                                               n_cores = 1, verbose = FALSE))
    cache <<- list(two = two, sim = sim, inputs = inputs, start = start,
                   fit = fit, fit_1 = fit_1)
    cache
  }
})

test_that("kernel_prep() accepts two copies of one layer, which match at a shared start", {
  skip_on_cran()
  fx <- make_two_scale_fixture()
  shared <- kernel_prep(pts = fx$sim$pts, raster_stack = fx$two, max_D = 500,
                        kernel = "gaussian", bin = TRUE, verbose = FALSE)
  expect_true(all(c("hab_near", "hab_far") %in% names(shared$kernel_dat)))
  # With one shared starting sigma the two kernel means are identical
  expect_equal(shared$kernel_dat$hab_near, shared$kernel_dat$hab_far)
  # Distinct starting sigmas give distinct starting columns
  expect_false(isTRUE(all.equal(fx$inputs$kernel_dat$hab_near,
                                fx$inputs$kernel_dat$hab_far)))
})

test_that("distinct starts separate two scales of one layer", {
  skip_on_cran()
  fx <- make_two_scale_fixture()
  s <- fx$fit$scale_est[, "Mean"]
  names(s) <- rownames(fx$fit$scale_est)
  expect_true(all(is.finite(s)))
  # Both scales land within a factor of two of the truth, well apart
  expect_lt(abs(log(s[["hab_near"]] / 25)), log(2))
  expect_lt(abs(log(s[["hab_far"]] / 120)), log(2))
  expect_gt(s[["hab_far"]] / s[["hab_near"]], 2)
  # The refit backend reaches the same scales from the same starts
  refit <- suppressWarnings(multiScale_optim(fx$start, fx$inputs, backend = "refit",
                                             par = c(50, 200) / 500,
                                             n_cores = 1, verbose = FALSE))
  expect_equal(unname(refit$scale_est[, "Mean"]), unname(s), tolerance = 1e-2)
})

test_that("the joint surface of two copies is a mirror image across the diagonal", {
  skip_on_cran()
  fx <- make_two_scale_fixture()
  pair <- profile_sigma_pair(fx$fit, n_pts = 10, verbose = FALSE)
  s <- pair$surface
  # Swapping the two scales, with their coefficients, gives the same fit
  key <- paste(signif(s$hab_near, 10), signif(s$hab_far, 10))
  mirror <- match(paste(signif(s$hab_far, 10), signif(s$hab_near, 10)), key)
  both <- !is.na(mirror) & is.finite(s$LL) & is.finite(s$LL[mirror]) &
    s$hab_near != s$hab_far
  expect_gt(sum(both), 20)
  expect_equal(s$LL[both], s$LL[mirror][both], tolerance = 1e-6)
  # The best one-scale fit lies below the joint 95% cutoff for two scales
  expect_lt(-fx$fit_1$optim_results$value, pair$cutoff)
})
