# Opt-in Gaussian log scores for cross_validate() and cross_validate_glm().
# Each fold freezes its training residual variance (training deviance divided
# by the number of analysis rows) and scores held-out rows with a normal
# density. The defaults stay rmse and mae, and a Gaussian log score is
# compared only with other Gaussian results.

skip_on_cran()

# A positive continuous response, so Gaussian and Gamma candidates can share it
gaussian_cv_data <- function() {
  set.seed(4021)
  n <- 60L
  x <- rnorm(n)
  d <- data.frame(x = x, y = exp(0.6 + 0.35 * x + rnorm(n, sd = 0.25)),
                  row.names = paste0("r", seq_len(n)))
  ids <- rownames(d)
  folds <- stats::setNames(lapply(0:2, function(k) list(
    analysis = ids[seq_len(n) %% 3L != k], assessment = ids[seq_len(n) %% 3L == k])),
    c("a", "b", "c"))
  list(data = d, folds = folds)
}

with_log <- c("rmse", "mae", "neg_log_score")

test_that("Gaussian CV keeps its default scores and columns", {
  f <- gaussian_cv_data()
  res <- cross_validate_glm(y ~ x, f$data, f$folds, family = "gaussian")
  expect_identical(res$settings$metrics, c("rmse", "mae"))
  expect_null(res$settings$gaussian_density)
  expect_false("residual_sd" %in% names(res$predictions))
  expect_identical(names(res$training$a), "coefficients")
})

test_that("a requested Gaussian log score uses each fold's frozen training variance", {
  f <- gaussian_cv_data()
  base <- cross_validate_glm(y ~ x, f$data, f$folds, family = "gaussian")
  res <- cross_validate_glm(y ~ x, f$data, f$folds, family = "gaussian", metrics = with_log)
  expect_true(res$complete)
  expect_identical(res$settings$gaussian_density, "native_gaussian_deviance_scale")
  for (name in names(f$folds)) {
    split <- f$folds[[name]]
    train <- stats::glm(y ~ x, data = f$data[split$analysis, ])
    variance <- stats::deviance(train) / length(split$analysis)
    d <- res$training[[name]]$gaussian_density
    expect_equal(d$dispersion, variance, tolerance = 1e-12)
    expect_identical(d$convention, "native_gaussian_deviance_scale")
    rows <- res$predictions[res$predictions$fold == name, ]
    expect_equal(rows$residual_sd, rep(sqrt(variance), nrow(rows)), tolerance = 1e-12)
    mu <- stats::predict(train, newdata = f$data[rows$row_id, ])
    expect_equal(rows$neg_log_score,
                 unname(-stats::dnorm(f$data[rows$row_id, "y"], mu, sqrt(variance), log = TRUE)),
                 tolerance = 1e-10)
  }
  # Pooled score is the mean per-row loss; the mean-based scores are unchanged
  pooled <- res$summary$estimate[res$summary$metric == "neg_log_score"]
  expect_equal(pooled, mean(res$predictions$neg_log_score), tolerance = 1e-12)
  expect_identical(res$predictions$rmse, base$predictions$rmse)
  expect_identical(res$summary[res$summary$metric != "neg_log_score", ], base$summary)
})

test_that("cv_tab() ranks Gaussian candidates by log score and rejects altered records", {
  f <- gaussian_cv_data()
  slope <- cross_validate_glm(y ~ x, f$data, f$folds, family = "gaussian", metrics = with_log)
  null <- cross_validate_glm(y ~ 1, f$data, f$folds, family = "gaussian", metrics = with_log)
  tab <- cv_tab(list(slope = slope, null = null), metric = "neg_log_score")
  expect_identical(tab$Modnames[1L], "slope")
  expect_equal(tab$Score[tab$Modnames == "null"], mean(null$predictions$neg_log_score),
               tolerance = 1e-12)
  # A candidate without the log score cannot enter a log-score comparison
  plain <- cross_validate_glm(y ~ 1, f$data, f$folds, family = "gaussian")
  expect_error(cv_tab(list(slope = slope, plain = plain), metric = "neg_log_score"),
               "record the requested metric")
  # Altered residual SDs, training variances, or labels are caught
  bad_sd <- slope
  bad_sd$predictions$residual_sd[1L] <- bad_sd$predictions$residual_sd[1L] * 1.01
  expect_error(cv_tab(list(bad = bad_sd, null = null), metric = "neg_log_score"),
               "residual SDs disagree")
  bad_var <- slope
  bad_var$training$b$gaussian_density$dispersion <- 2 * bad_var$training$b$gaussian_density$dispersion
  expect_error(cv_tab(list(bad = bad_var, null = null), metric = "neg_log_score"),
               "residual SDs disagree")
  bad_label <- slope
  bad_label$settings$gaussian_density <- NULL
  expect_error(cv_tab(list(bad = bad_label, null = null), metric = "neg_log_score"),
               "training-variance convention")
  bad_loss <- slope
  bad_loss$predictions$neg_log_score[2L] <- bad_loss$predictions$neg_log_score[2L] + 0.1
  expect_error(cv_tab(list(bad = bad_loss, null = null), metric = "neg_log_score"),
               "log scores disagree")
})

test_that("select_cv() keeps a shared Gaussian log score and drops an unshared one", {
  f <- gaussian_cv_data()
  slope <- cross_validate_glm(y ~ x, f$data, f$folds, family = "gaussian",
                              metrics = with_log, keep_selection = TRUE)
  null <- cross_validate_glm(y ~ 1, f$data, f$folds, family = "gaussian",
                             metrics = with_log, keep_selection = TRUE)
  both <- select_cv(list(slope = slope, null = null))
  expect_true(both$complete)
  expect_true("neg_log_score" %in% both$selection$metrics)
  expect_true("residual_sd" %in% names(both$predictions))
  expect_equal(both$summary$estimate[both$summary$metric == "neg_log_score"],
               mean(both$predictions$neg_log_score), tolerance = 1e-12)
  # The selection result is itself comparable by log score
  expect_silent(cv_tab(list(selected = both, null = null), metric = "neg_log_score"))
  plain <- cross_validate_glm(y ~ 1, f$data, f$folds, family = "gaussian",
                              keep_selection = TRUE)
  mixed <- select_cv(list(slope = slope, plain = plain))
  expect_true(mixed$complete)
  expect_identical(mixed$selection$metrics, c("rmse", "mae"))
  expect_true("neg_log_score" %in% mixed$selection$metrics_dropped)
  expect_false("residual_sd" %in% names(mixed$predictions))
})

test_that("a Gaussian log score is not compared with a Gamma log score", {
  f <- gaussian_cv_data()
  normal <- cross_validate_glm(y ~ x, f$data, f$folds, family = "gaussian",
                               metrics = with_log, keep_selection = TRUE)
  gamma <- cross_validate_glm(y ~ x, f$data, f$folds, family = "Gamma",
                              keep_selection = TRUE)
  expect_error(cv_tab(list(normal = normal, gamma = gamma), metric = "neg_log_score"),
               "compares only with other Gaussian results")
  expect_identical(nrow(cv_tab(list(normal = normal, gamma = gamma), metric = "rmse")), 2L)
  picked <- select_cv(list(normal = normal, gamma = gamma))
  expect_true(picked$complete)
  expect_false("neg_log_score" %in% picked$selection$metrics)
  expect_true("neg_log_score" %in% picked$selection$metrics_dropped)
  expect_false("residual_sd" %in% names(picked$predictions))
})

test_that("cross_validate() freezes the training variance of each fitted scale model", {
  rs <- sim_rast(dim = 60, resolution = 10, user_seed = 3)
  sim <- sim_dat(alpha = 1, beta = 0.8, kernel = "gaussian", type = "gaussian",
                 StDev = 0.5, sigma = 40, n_points = 60,
                 raster_stack = rs[["cont2"]], max_D = 180, user_seed = 3)
  inputs <- kernel_prep(pts = sim$pts, raster_stack = rs[["cont2"]], max_D = 180,
                        kernel = "gaussian", verbose = FALSE)
  ids <- rownames(inputs$kernel_dat)
  dat <- data.frame(y = sim$df$y, row.names = ids)
  folds <- stats::setNames(lapply(0:2, function(k) list(
    analysis = ids[seq_along(ids) %% 3L != k], assessment = ids[seq_along(ids) %% 3L == k])),
    c("a", "b", "c"))
  res <- suppressWarnings(cross_validate(y ~ cont2, dat, inputs, folds,
                                         family = "gaussian", metrics = with_log,
                                         keep_fits = TRUE))
  expect_true(res$complete)
  for (name in names(folds)) {
    model <- res$fits[[name]]$opt_mod
    variance <- stats::deviance(model) / length(folds[[name]]$analysis)
    expect_equal(res$training[[name]]$gaussian_density$dispersion, variance, tolerance = 1e-12)
    rows <- res$predictions[res$predictions$fold == name, ]
    expect_equal(rows$neg_log_score,
                 -stats::dnorm(rows$observed, rows$prediction, sqrt(variance), log = TRUE),
                 tolerance = 1e-10)
  }
  # Unsupported scores are still rejected
  expect_error(cross_validate(y ~ cont2, dat, inputs, folds, family = "gaussian",
                              metrics = c("rmse", "brier")),
               "supported for this family")
})
