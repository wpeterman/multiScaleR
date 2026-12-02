# Rank-uniformity statistics for simulation-based calibration (SBC).
#
# Developer script, not part of the package (tools/validation is in
# .Rbuildignore). Plain base R, so the SBC package is not needed.
#
# Ranks take the values 0..L, where L is the number of thinned posterior
# draws compared with each true value. When the computation is correct, the
# ranks are discrete uniform on those L + 1 values (Talts et al. 2018; Modrak
# et al. 2025). The ECDF test follows the simulation method of Sailynoja,
# Burkner, and Vehtari (2022): the ECDF of the ranks is compared with
# pointwise binomial limits at every interior rank value, and the pointwise
# level is adjusted by simulation so that the whole ECDF stays inside the band
# with probability 1 - alpha.

# Smallest two-sided pointwise binomial tail probability of the rank ECDF,
# evaluated at z_j = j / (L + 1) for j = 1..L. Small values mean the ECDF
# strays far from the uniform CDF somewhere. This is the "gamma" discrepancy.
sbc_ecdf_gamma <- function(ranks, L) {
  N <- length(ranks)
  z <- seq_len(L) / (L + 1)
  # N * ECDF(z_j) is the number of ranks below j
  cnt <- cumsum(tabulate(ranks + 1L, nbins = L + 1L))[seq_len(L)]
  min(2 * pmin(stats::pbinom(cnt, N, z), 1 - stats::pbinom(cnt - 1, N, z)), 1)
}

# Null distribution of gamma for N ranks on 0..L, by simulation. Cached by
# (N, L, M) because many quantities share the same N. The caller's
# random-number state is restored afterward.
.sbc_gamma_cache <- new.env()
sbc_gamma_null <- function(N, L, M = 4000L, seed = 20261130L) {
  key <- paste(N, L, M, seed, sep = "_")
  if (!is.null(.sbc_gamma_cache[[key]])) return(.sbc_gamma_cache[[key]])
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  g <- vapply(seq_len(M), function(i)
    sbc_ecdf_gamma(sample.int(L + 1L, N, TRUE) - 1L, L), 0)
  .sbc_gamma_cache[[key]] <- g
  g
}

# ECDF uniformity test: Monte Carlo p-value and its Monte Carlo standard error.
sbc_ecdf_test <- function(ranks, L, M = 4000L) {
  g0 <- sbc_gamma_null(length(ranks), L, M)
  obs <- sbc_ecdf_gamma(ranks, L)
  p <- (sum(g0 <= obs) + 1) / (M + 1)
  c(gamma = obs, p_ecdf = p, p_ecdf_mcse = sqrt(p * (1 - p) / M))
}

# Simultaneous 1 - alpha band for the ECDF difference plot. The adjusted
# pointwise level is the alpha quantile of the null gamma distribution.
sbc_ecdf_band <- function(N, L, alpha = 0.05, M = 4000L) {
  gam <- stats::quantile(sbc_gamma_null(N, L, M), alpha, names = FALSE)
  z <- seq_len(L) / (L + 1)
  data.frame(z = z, lower = stats::qbinom(gam / 2, N, z) / N - z,
             upper = stats::qbinom(1 - gam / 2, N, z) / N - z, gamma_adj = gam)
}

# Chi-square test on B equal-width rank bins. Uses the largest of 20, 10, 5,
# 4, or 2 bins that divides L + 1 and leaves at least 5 expected ranks per
# bin; NA when none does.
sbc_chisq_ranks <- function(ranks, L) {
  N <- length(ranks)
  B <- c(20L, 10L, 5L, 4L, 2L)
  B <- B[(L + 1L) %% B == 0L & N / B >= 5]
  if (!length(B)) return(c(chisq = NA_real_, p_chisq = NA_real_, bins = NA_real_))
  B <- B[1L]
  obs <- tabulate(ranks %/% ((L + 1L) %/% B) + 1L, nbins = B)
  e <- N / B
  x2 <- sum((obs - e)^2 / e)
  c(chisq = x2, p_chisq = stats::pchisq(x2, B - 1, lower.tail = FALSE), bins = B)
}

# Shape summaries with Monte Carlo standard errors under the uniform null.
# mean_u is the mean of rank / L: 0.5 when calibrated, above 0.5 when the
# truth tends to sit above the posterior (posterior shifted low). var_ratio is
# the rank variance over its uniform value: above 1 is a U shape (posterior
# too narrow), below 1 a hump (posterior too wide). A uniform variable has
# kurtosis 1.8, so the sample variance has relative SE sqrt(0.8 / N).
sbc_rank_shape <- function(ranks, L) {
  N <- length(ranks)
  u <- ranks / L
  v0 <- ((L + 1)^2 - 1) / 12 / L^2
  c(mean_u = mean(u), mean_u_mcse = sqrt(v0 / N),
    var_ratio = stats::var(u) / v0, var_ratio_mcse = sqrt(0.8 / N))
}

# Coverage of central intervals with binomial Monte Carlo standard errors.
sbc_coverage <- function(flags) {
  flags <- flags[!is.na(flags)]
  p <- mean(flags)
  n <- length(flags)
  c(coverage = p, mcse = sqrt(p * (1 - p) / n), n = n)
}

# Power of the ECDF test (alpha = 0.05) against a shifted or rescaled
# posterior. The correct posterior is standardized to N(0, 1); the computed
# one is N(b, s^2), so each rank is Binomial(L, Phi((theta - b) / s)). Returns
# the rejection rate over R simulated SBC runs of N simulations each.
sbc_power <- function(N, L, b, s, R = 400L, alpha = 0.05, seed = 1L) {
  crit <- stats::quantile(sbc_gamma_null(N, L), alpha, names = FALSE)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  mean(vapply(seq_len(R), function(r) {
    th <- stats::rnorm(N)
    sbc_ecdf_gamma(stats::rbinom(N, L, stats::pnorm((th - b) / s)), L) < crit
  }, TRUE))
}
