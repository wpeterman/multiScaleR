# The search-extent (max_D) diagnostic must name the covariate that triggered
# it. `kernel_dist()` returns a data frame with covariates as row names, and
# extracting its first column used to drop them, so `variables` was NULL and
# neither the verbose warning nor summary() could say which scale was long.

test_that("max_D diagnostic keeps covariate names from kernel_dist()", {
  # Same shape as `kernel_dist(fit, dimension = "1d")`: a data frame, one row
  # per covariate, row names are the covariate names.
  scale_D <- data.frame(Mean = c(400, 1257), `2.5%` = NA_real_,
                        `97.5%` = NA_real_, check.names = FALSE,
                        row.names = c("forest", "road"))
  diag <- .max_distance_diagnostic(scale_D = scale_D, max_D = 2000)

  expect_true(diag$triggered)
  expect_identical(diag$variables, "road")
  expect_named(diag$effective_distance, c("forest", "road"))
  expect_named(diag$ratio, c("forest", "road"))
  # Numerical results are unchanged by the fix.
  expect_equal(unname(diag$ratio), 2000 / c(400, 1257))
  expect_equal(diag$suggested_max_D, 2 * 1257)

  # The headline names the covariate, its distance, and max_D.
  headline <- format_max_distance_warning(list(max_distance = diag))$headline
  expect_identical(headline, paste(
    "The estimated scale of effect is more than half of max_D (2000)",
    "for: road (1257)."))

  # Several flagged covariates are listed with their own distances.
  both <- .max_distance_diagnostic(scale_D = scale_D, max_D = 700)
  expect_match(format_max_distance_warning(list(max_distance = both))$headline,
               "for: forest (400), road (1257).", fixed = TRUE)
})

test_that("max_D headline falls back when names or distances are missing", {
  # Hand-built or older diagnostics may lack distances; list names only.
  bare <- list(triggered = TRUE, variables = "cont1", suggested_max_D = 10)
  expect_identical(format_max_distance_warning(list(max_distance = bare))$headline,
                   "The estimated scale of effect is more than half of max_D for: cont1.")
  # No stored diagnostic: generic headline and no suggested value.
  none <- format_max_distance_warning(NULL)
  expect_identical(none$headline,
                   "The estimated scale of effect is more than half of max_D.")
  expect_true(is.na(none$suggested_max_D))
  expect_output(.msr_cat_max_distance_warning(NULL), "Refit with max_D in")
})

test_that("a fitted model's max_D diagnostic names the covariate", {
  fix <- make_core_fixture()

  # The diagnostic stored by multiScale_optim() carries the covariate name.
  stored <- diagnostics(fix$opt)$max_distance
  expect_named(stored$effective_distance, "cont1")
  expect_named(stored$ratio, "cont1")

  # Rebuilding it from the real kernel_dist() output with a max_D that the
  # 1-D 90% distance exceeds by more than half names that covariate.
  scale_D <- kernel_dist(fix$opt, dimension = "1d")
  tight <- .max_distance_diagnostic(scale_D = scale_D,
                                    max_D = 1.5 * scale_D[1, "Mean"])
  expect_true(tight$triggered)
  expect_identical(tight$variables, "cont1")

  # print() and summary() share the warning text, which names the covariate.
  warn_obj <- fix$opt
  warn_obj$warn_message <- c(0, 1)
  warn_obj$diagnostics$max_distance <- tight
  for (out in list(capture.output(print(warn_obj)),
                   capture.output(print(summary(warn_obj))))) {
    out <- paste(out, collapse = "\n")
    expect_match(out, paste0("for: cont1 (", round(scale_D[1, "Mean"], 2), ")"),
                 fixed = TRUE)
    expect_match(out, "Cells beyond max_D are not used", fixed = TRUE)
    expect_match(out, paste0("Refit with max_D >= ", round(tight$suggested_max_D, 2)),
                 fixed = TRUE)
  }
})

test_that("verbose multiScale_optim() names the covariate in the max_D warning", {
  fix <- make_core_fixture()
  # A 1-D distance of 200 against max_D = 250 triggers the warning.
  out <- capture.output(fit <- suppressWarnings(with_mocked_bindings(
    multiScale_optim(fitted_mod = fix$fitted_mod,
                     kernel_inputs = fix$kernel_inputs,
                     par = 40 / fix$kernel_inputs$unit_conv,
                     n_cores = NULL, verbose = TRUE),
    kernel_dist = function(...) data.frame(Mean = 200, `2.5%` = NA_real_,
                                           `97.5%` = NA_real_, check.names = FALSE,
                                           row.names = "cont1"),
    .package = "multiScaleR")))
  expect_true(fit$diagnostics$max_distance$triggered)
  expect_true(any(grepl(
    "more than half of max_D (250) for: cont1 (200).", out, fixed = TRUE)))
})

test_that("out-of-range par values warn with the search range", {
  # A sigma in map units (500) instead of sigma / max_D.
  expect_warning(
    .msr_par_range_warning(par = c(0.2, 500), lower = c(0.04, 0.04),
                           upper = c(1, 1), labels = c("forest", "road"),
                           is_shape = c(FALSE, FALSE), unit_conv = 250),
    paste("`par` is outside the search range for: road (500).",
          "Each sigma in `par` is sigma / max_D and must lie in [0.04, 1],",
          "from min_D to max_D. Divide a sigma in map units by max_D (250).",
          "The search starts from the nearest bound instead."),
    fixed = TRUE)
  # Shapes have their own range.
  expect_warning(
    .msr_par_range_warning(par = c(0.2, 0.5), lower = c(0.04, 0.75),
                           upper = c(1, 50), labels = c("road", "shape of road"),
                           is_shape = c(FALSE, TRUE), unit_conv = 250),
    "shape of road (0.5). Each exponential-power shape in `par` must lie in [0.75, 50].",
    fixed = TRUE)
  # Values on the bounds are inside the range.
  expect_no_warning(
    .msr_par_range_warning(par = c(0.04, 1), lower = c(0.04, 0.04),
                           upper = c(1, 1), labels = c("forest", "road"),
                           is_shape = c(FALSE, FALSE), unit_conv = 250))
})

test_that("multiScale_optim() warns about an out-of-range refit start", {
  fix <- make_core_fixture()
  # 40 m given in map units instead of 40 / max_D.
  expect_warning(
    multiScale_optim(fitted_mod = fix$fitted_mod,
                     kernel_inputs = fix$kernel_inputs,
                     par = 40, n_cores = NULL, verbose = FALSE),
    "`par` is outside the search range for: cont1 (40)", fixed = TRUE)
})
