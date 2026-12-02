# fit_gdr_response_field() stops when a declared start fails its eligibility
# gates. The error names each failed start and gate, through
# .msr_gdr_start_failure(), so a check log from another machine shows the
# cause without the audit files.

test_that("a failed GDR field start names the gates it failed", {
  describe <- multiScaleR:::.msr_gdr_start_failure
  ok_cov <- list(status = "available", pdHess = TRUE,
    fixed_covariance_positive_definite = TRUE,
    joint_precision_positive_definite = TRUE, covariance_at_optimizer = TRUE,
    covariance_at_current_latent_mode = TRUE,
    current_fixed_coordinates_at_optimizer = TRUE,
    conditional_latent_precision_positive_definite = TRUE,
    conditional_latent_stationary = TRUE, returned_value_gap = 0,
    maximum_absolute_gradient = 1e-5)

  # A fit that stopped with an error reports the error.
  expect_identical(describe(list(status = "failed", error = "boom")), "fit failed: boom")

  # A nonzero code, warnings, failed covariance conditions, a misaligned
  # value, and a large gradient are each named.
  bad_cov <- utils::modifyList(ok_cov, list(status = "unusable", pdHess = FALSE,
    returned_value_gap = 3e-6, maximum_absolute_gradient = 2e-3))
  msg <- describe(list(status = "returned", convergence = 1L,
    warnings = c("NaNs produced", "another"), covariance = bad_cov))
  expect_match(msg, "convergence code 1", fixed = TRUE)
  expect_match(msg, "2 warning(s), first: NaNs produced", fixed = TRUE)
  expect_match(msg, "covariance: pdHess, returned_value_gap 3e-06", fixed = TRUE)
  expect_match(msg, "max |gradient| 0.002", fixed = TRUE)

  # A record that passes every gate falls back to a generic label.
  expect_identical(describe(list(status = "returned", convergence = 0L,
    covariance = ok_cov)), "eligibility gate")
})

test_that("a changed GDR provider fingerprint names its fields", {
  changes <- multiScaleR:::.msr_gdr_provider_changes
  recorded <- list(TMB_version = "1.9.25", TMB_DLL_sha256 = "abcdef0123456789", extra = "x")
  current <- list(TMB_version = "1.9.25", TMB_DLL_sha256 = "0123456789abcdef")
  expect_identical(changes(recorded, current),
    c("TMB_DLL_sha256 abcdef012345 -> 0123456789ab", "extra x -> NULL"))
  expect_identical(changes(recorded, recorded), character(0))
})

test_that("the GDR constructor fingerprint ignores source references", {
  # A package installed with its source kept (as R-hub installs them) carries
  # srcref attributes whose srcfile environment can change during a session.
  f <- eval(parse(text = "function(x, y = 2) {\n  z <- x + y\n  z * 2\n}", keep.source = TRUE))
  fingerprint <- multiScaleR:::.msr_gdr_function_hash
  serialized <- function(fun) multiScaleR:::.msr_gdr_hash(list(formals(fun), body(fun)))
  before <- fingerprint(f)
  before_serialized <- serialized(f)
  assign("touched", TRUE, envir = attr(body(f), "srcfile"))
  # A hash of the serialized objects drifts; the fingerprint does not.
  expect_false(identical(serialized(f), before_serialized))
  expect_identical(fingerprint(f), before)
  expect_identical(fingerprint(compiler::cmpfun(f)), before)
})
