# CRAN runs a fast subset of this suite, because the whole package check
# there must stay within CRAN's time limit. GitHub Actions sets NOT_CRAN=true
# and runs everything.
#
# What runs on CRAN: quick unit tests, tests that reach compiled code, and
# the core workflow (kernel_prep(), multiScale_optim(), profile_sigma(),
# cross-validation, prediction). What skips on CRAN, with skip_on_cran():
# slow integration tests of specialized or experimental backends, and checks
# that repeat a costly fit. Loops over many equivalent cases run a
# representative subset on CRAN through cran_values().

# TRUE where testthat::skip_on_cran() skips: on CRAN, and in any
# non-interactive session where NOT_CRAN is not "true". This is the rule of
# testthat's internal on_cran().
on_cran <- function() {
  not_cran <- Sys.getenv("NOT_CRAN")
  if (identical(not_cran, "")) !interactive() else !isTRUE(as.logical(not_cran))
}

# Every case off CRAN; on CRAN only `cran`, a subset that keeps each code
# path a loop exercises.
cran_values <- function(full, cran) {
  if (on_cran()) cran else full
}
