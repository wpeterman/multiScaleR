test_that("failed legacy refits cannot close a bracket or establish a bound", {
  side <- function(evaluate, max_expand = 5L) {
    profile_sigma_side("upper", 1, 3, 1.920729, list(value = 0, par_full = 1),
                       evaluate, max_expand = max_expand)
  }
  for (value in c(1e20, 1e60, NA_real_)) {
    fit <- side(function(candidate, start) list(value = value, par_full = candidate, convergence = 0L))
    expect_identical(fit, list(endpoint = NA_real_, method = "profile-unresolved"))
  }
  # An unconverged refit above the cutoff cannot end the interval at a bound.
  bad_bound <- side(function(candidate, start) {
    list(value = if (candidate == 3) 4 else 0, par_full = candidate,
         convergence = if (candidate == 3) 52L else 0L)
  }, max_expand = 1L)
  expect_identical(bad_bound, list(endpoint = NA_real_, method = "profile-unresolved"))

  bad_midpoint <- side(function(candidate, start) {
    list(value = 4, par_full = candidate, convergence = if (candidate == 1.5) 0L else 1L)
  })
  expect_identical(bad_midpoint, list(endpoint = NA_real_, method = "profile-unresolved"))
  valid_bound <- side(function(candidate, start) list(value = 0, par_full = candidate, convergence = 0L))
  expect_identical(valid_bound, list(endpoint = 3, method = "profile_bound"))
  # A valid value below the cutoff places a point inside whatever the code.
  early_stop <- side(function(candidate, start) list(value = 0, par_full = candidate, convergence = 52L))
  expect_identical(early_stop, valid_bound)
})

test_that("refits that stop early keep the limits found by converged refits", {
  # One profiled sigma and one nuisance parameter. The profile is
  # 4 * (sigma - 1)^2, so the 95% limits sit near 1 -/+ 0.69.
  cutoff <- stats::qchisq(.95, 1L) / 2
  mle <- list(value = 0, par_full = c(1, 0))
  run <- function(code) {
    calls <- new.env()
    local_mocked_bindings(profile_eval = function(object, fixed_index, fixed_value, start_full,
                                                  lower, upper, ...) {
      key <- format(fixed_value, digits = 17)
      calls[[key]] <- (if (is.null(calls[[key]])) 0L else calls[[key]]) + 1L
      value <- 4 * (fixed_value - 1)^2
      list(value = value, par_full = c(fixed_value, start_full[2L] + .1),
           convergence = code(value, calls[[key]]), warnings = character())
    })
    profile_single_sigma(NULL, 1L, mle, c(.1, -5), c(10, 5), cutoff)
  }
  clean <- run(function(value, call) 0L)
  expect_identical(clean$method, "profile")
  # Code 52 below the cutoff: the same limits.
  inside <- run(function(value, call) if (value < cutoff) 52L else 0L)
  expect_identical(inside, clean)
  # Code 52 above the cutoff that converges on a restart: the same limits.
  restart <- run(function(value, call) if (value >= cutoff && call == 1L) 52L else 0L)
  expect_identical(restart, clean)
  # Code 52 above the cutoff where a restart cannot lower the value: the
  # point is confirmed and the limits match.
  confirmed <- run(function(value, call) if (value >= cutoff) 52L else 0L)
  expect_identical(confirmed, clean)

  # Code 52 above the cutoff while a restart keeps lowering the value:
  # unresolved, not a limit.
  calls <- new.env()
  local_mocked_bindings(profile_eval = function(object, fixed_index, fixed_value, start_full,
                                                lower, upper, ...) {
    key <- format(fixed_value, digits = 17)
    calls[[key]] <- (if (is.null(calls[[key]])) 0L else calls[[key]]) + 1L
    value <- 4 * (fixed_value - 1)^2
    if (value >= cutoff) value <- value + 1 / calls[[key]]
    list(value = value, par_full = c(fixed_value, start_full[2L] + .1),
         convergence = if (value >= cutoff) 52L else 0L, warnings = character())
  })
  stuck <- profile_single_sigma(NULL, 1L, mle, c(.1, -5), c(10, 5), cutoff)
  expect_identical(stuck$method, "profile-unresolved")
  expect_true(anyNA(stuck$interval))
})

test_that("a joint interval stops at the first crossing before a supported bound", {
  fn <- function(z) 8 * (z[1L]^2 - 1)^2 + (z[2L] - .3 * z[1L])^2
  theta <- c(focal = -1, nuisance = -.3)
  par <- list(lower = c(-2, -2), upper = c(1.05, 2), start = theta,
              type = rep("log_sigma", 2L))
  cutoff <- stats::qchisq(.95, 1L) / 2
  expect_lt(fn(c(1.05, .3 * 1.05)), cutoff)
  result <- .msr_joint_profile(fn, theta, 0, par, .95)
  expect_equal(result$limits["focal", "upper"], -sqrt(1 - sqrt(cutoff / 8)), tolerance = 1e-4)
  expect_false(result$bound_limited["focal", "upper"])
  # The supported bound beyond the first crossing is reported, not hidden.
  expect_true(result$disconnected["focal", "upper"])
  expect_false(result$disconnected["focal", "lower"])
})

test_that("joint profiles search the kappa = 0 basin and flag disconnected support", {
  # Two kappa basins whose depth changes with log sigma. The optimum is at
  # kappa = 1.5, but beyond |log sigma| = 0.5 the kappa = 0 basin is lower.
  A <- function(s) 2 - 2 * s^2
  B <- function(s) 1 + 2 * s^2
  fn <- function(th) 4 * th[1L]^2 - A(th[1L]) * exp(-(th[2L] - 1.5)^2 / .1) -
    B(th[1L]) * exp(-th[2L]^2 / .02)
  par <- data.frame(parameter = c("sigma:x", "kappa:x"), type = c("log_sigma", "kappa"),
                    lower = c(-2, 0), upper = c(2, 10), start = c(.3, 1))
  theta <- c("sigma:x" = 0, "kappa:x" = 1.5)
  half <- stats::qchisq(.95, 1L) / 2
  result <- .msr_joint_profile(fn, theta, -2, par, .95)
  # Sigma limits come from the kappa = 0 basin, where the profile is 2 s^2 - 1.
  expect_equal(unname(result$limits["sigma:x", ]), c(-1, 1) * sqrt((1 - (2 - half)) / 2),
               tolerance = 1e-4)
  # The kappa interval is the region around 1.5. kappa = 0 is supported again
  # beyond the lower limit, so that side is disconnected.
  width <- sqrt(-.1 * log((2 - half) / 2))
  expect_equal(unname(result$limits["kappa:x", ]), 1.5 + c(-1, 1) * width, tolerance = 1e-4)
  expect_identical(unname(result$disconnected["kappa:x", ]), c(TRUE, FALSE))
  expect_identical(unname(result$status), c("profile", "profile"))
})

test_that("a joint profile that finds a better optimum or fails keeps the fit", {
  # The stated optimum misses the minimum at z2 = 1, so a refit goes lower.
  fn <- function(z) z[1L]^2 + (z[2L] - 1)^2
  par <- list(lower = c(-3, -3), upper = c(3, 3))
  expect_warning(better <- .msr_joint_profile(fn, c(a = 0, b = 0), 1, par, .95),
                 "higher joint likelihood")
  expect_true(all(is.na(better$limits)))
  expect_identical(unname(better$status), c("better_optimum", "better_optimum"))
  # A stored value far below every refit fails the profile check.
  expect_warning(failed <- .msr_joint_profile(fn, c(a = 0, b = 1), -10, par, .95),
                 "could not be computed")
  expect_true(all(is.na(failed$limits)))
  expect_identical(unname(failed$status), c("failed", "failed"))
})

test_that("joint printing keeps resolved profile limits and names unresolved ones", {
  tab <- data.frame(parameter = c("sigma:habitat", "kappa:habitat"), estimate = c(250, .8),
                    wald_lower = c(150, .1), wald_upper = c(400, 1.5),
                    profile_lower = c(NA, NA), profile_upper = c(420, 1.7),
                    bound_limited = c(FALSE, FALSE), disconnected = c(FALSE, TRUE))
  shown <- .msr_joint_print_table(tab, c("parameter", "estimate"), 95, 4)
  expect_identical(names(shown)[3:4], c("95% lower (profile)", "95% upper (profile)"))
  expect_equal(shown[[4]], c(420, 1.7))
  notes <- .msr_joint_notes(list(uncertainty = list(method = "hessian", at_bound = character()),
                                 parameters = tab, share = character()))
  expect_true(any(grepl("unresolved \\(NA\\) for: sigma:habitat, kappa:habitat", notes)))
  expect_true(any(grepl("supported beyond the profile limits for: kappa:habitat", notes)))
  # Fits saved before these columns existed print without the new notes.
  old <- tab[, setdiff(names(tab), c("profile_lower", "profile_upper", "disconnected"))]
  expect_length(.msr_joint_notes(list(uncertainty = list(method = "hessian"), parameters = old,
                                      share = character())), 1L)
})

test_that("a penalized joint refit leaves only its affected limit unresolved", {
  fn <- function(z) if (z[1L] >= .125) .msr_joint_penalty else 10 * sum(z^2)
  par <- list(lower = c(-1, -1), upper = c(1, 1))
  result <- .msr_joint_profile(fn, c(focal = 0, nuisance = 0), 0, par, .95)
  expect_true(is.na(result$limits["focal", "upper"]))
  expect_false(result$bound_limited["focal", "upper"])
  expect_equal(result$limits["focal", "lower"], -sqrt(stats::qchisq(.95, 1L) / 20), tolerance = 1e-4)
})

test_that("a failed midpoint cannot refine a bracket with valid endpoints", {
  at <- function(z, verify = TRUE) if (z > .625 && z < .75) NA_real_ else z^2
  expect_identical(.msr_profile_limit(at, 0, 2, .5, tol = 1e-5),
                   list(endpoint = NA_real_, bound_limited = FALSE, disconnected = FALSE))
})

test_that("a warm fit below the cutoff survives failed verification refits", {
  # The first two fits succeed. The recheck from the independent starts
  # fails, but the warm fit already places the point inside the interval.
  calls <- 0L
  at <- .msr_profile_points(function(z, seeds) {
    calls <<- calls + 1L
    if (calls <= 2L) list(value = z / 4, par = c(z, 0)) else NULL
  }, starts = rbind(c(0, 0), c(1, 1)), cutoff = 1, nearby = TRUE)
  expect_equal(at(0), 0)                    # fit from the independent starts
  expect_equal(at(2, verify = FALSE), .5)   # warm fit from the nearest solved point
  expect_equal(at(2), .5)                   # the recheck fails, so the warm value stands
  expect_identical(calls, 3L)
  expect_equal(at(2), .5)                   # now verified and cached
  expect_identical(calls, 3L)
})

test_that("analytic profiles count an unconverged start only below the cutoff", {
  skip_on_cran()
  fit <- profile_glm_fit(profile_glm_fixture(n = 120))
  starts <- rbind(fit$profile_fit$par)
  loose <- function(value) function(...) list(best = NULL, fits = list(list(par = 0)),
    records = data.frame(eligible = FALSE, value = value))
  base <- fit$optim_results$value
  local_mocked_bindings(.msr_multistart = loose(base + .5))
  # Below the cutoff the unconverged value counts; without a cutoff it does not.
  expect_equal(.msr_analytic_profile_fit(fit, 1L, fit$profile_fit$par[1L], starts,
                                         cutoff = base + 1.92)$value, base + .5)
  expect_null(.msr_analytic_profile_fit(fit, 1L, fit$profile_fit$par[1L], starts))
  local_mocked_bindings(.msr_multistart = loose(base + 3))
  expect_null(.msr_analytic_profile_fit(fit, 1L, fit$profile_fit$par[1L], starts,
                                        cutoff = base + 1.92))
})

test_that("profile point caching distinguishes adjacent floating-point values", {
  calls <- numeric()
  at <- .msr_profile_points(function(z, starts) {
    calls <<- c(calls, z)
    list(value = z, par = z)
  }, starts = matrix(0), cutoff = 2)
  a <- 1
  b <- 1 + .Machine$double.eps
  expect_identical(at(a), a)
  expect_identical(at(b), b)
  expect_identical(at(a), a)
  expect_identical(at(b), b)
  expect_identical(calls, c(a, b))
})

test_that("nearby starts accelerate interior fits and independent starts verify limits", {
  calls <- list()
  starts <- rbind(rep(0, 4), c(0, -2, 0, 0))
  at <- .msr_profile_points(function(z, seeds) {
    calls[[length(calls) + 1L]] <<- seeds
    list(value = if (nrow(seeds) == 1L) z else z / 4, par = c(z, z + 3, 0, 0))
  }, starts, cutoff = 1, nearby = TRUE)
  expect_equal(at(0), 0)
  expect_equal(at(.25, verify = FALSE), .25)
  expect_equal(calls[[2L]], matrix(c(0, 3, 0, 0), 1))
  expect_equal(at(.25), .25 / 4)
  expect_equal(calls[[3L]][1:2, ], starts)
  expect_equal(at(.25), .25 / 4)
  expect_length(calls, 3L)

  # A single nearby solution would reject this point. The other starts
  # produce a supported solution.
  expect_equal(at(2, verify = FALSE), .5)
  expect_equal(nrow(calls[[4L]]), 1L)
  expect_equal(calls[[5L]][1:2, ], starts)
  expect_equal(at(4), 1)
  expect_equal(calls[[6L]][1:2, ], starts)
})

test_that("an unresolved profile limit stays missing in the summary distance table", {
  skip_on_cran()
  fit <- profile_glm_fit(profile_glm_fixture(n = 120))
  estimate <- fit$profile_fit$par[1L]
  refit <- .msr_analytic_profile_fit
  local_mocked_bindings(.msr_analytic_profile_fit = function(object, index, value, starts, ...) {
    if (value > estimate) return(NULL)
    refit(object, index, value, starts, ...)
  }, .package = "multiScaleR")

  reported <- summary(fit, profile = TRUE)
  expect_identical(unname(attr(reported$opt_scale, "interval_method")), "profile-unresolved")
  expect_true(is.finite(reported$opt_scale[["2.5%"]]))
  expect_true(is.na(reported$opt_scale[["97.5%"]]))
  expect_true(is.finite(reported$opt_dist[["2.5%"]]))
  expect_true(is.na(reported$opt_dist[["97.5%"]]))
})
