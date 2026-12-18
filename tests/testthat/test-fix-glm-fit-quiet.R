# The analytic objectives call glm.fit() at trial parameter values and check
# convergence themselves (refine, reject, or Newton steps follow). glm.fit()'s
# "algorithm did not converge" warning from those trials reached users during
# multiScale_optim(), profile_sigma(), and profile_predict(), although the
# final fits were clean. Only that warning is muffled.

test_that("trial glm.fit() calls drop only the nonconvergence warning", {
  set.seed(3)
  X <- cbind(1, stats::rnorm(50))
  y <- stats::rpois(50, exp(1 + X[, 2]))
  one_step <- stats::glm.control(maxit = 1)
  expect_warning(stats::glm.fit(X, y, family = stats::poisson(), control = one_step),
                 "did not converge")
  expect_warning(fit <- multiScaleR:::.msr_glm_fit_quiet(X, y, family = stats::poisson(),
                                                         control = one_step), NA)
  # The caller still sees the nonconvergence in the result.
  expect_false(fit$converged)

  # Other glm.fit() warnings still reach the user (here, a binomial response
  # that is not a whole number of successes).
  yb <- rep(c(0.3, 0.7), 25)
  expect_warning(multiScaleR:::.msr_glm_fit_quiet(X, yb, family = stats::binomial()),
                 "non-integer #successes")
})
