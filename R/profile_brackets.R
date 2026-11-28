# Exact key for a single optimizer coordinate, including adjacent doubles.
.msr_profile_point_key <- function(x) sprintf("%a", as.double(x))

# One cache per focal parameter and inference run. Any valid fit bounds the
# profile from above, so a fit below the cutoff certifies membership at a
# search point. A value at or above the cutoff needs a converged fit; fit_at()
# returns NULL when none qualifies. Use the independent starts as well as
# nearby fits to verify crossings, refinement points and bounds.
.msr_profile_points <- function(fit_at, starts, cutoff, nearby = FALSE) {
  cache <- new.env(parent = emptyenv())
  positions <- numeric()
  function(z, verify = TRUE) {
    key <- .msr_profile_point_key(z)
    cached <- get0(key, cache, inherits = FALSE)
    if (!is.null(cached) && (cached$verified || !verify)) return(cached$value)

    previous <- NULL
    if (nearby && length(positions)) {
      below <- which(positions < z)
      above <- which(positions > z)
      nearest <- c(below[which.max(positions[below])], above[which.min(positions[above])])
      nearest <- nearest[order(abs(positions[nearest] - z))]
      previous <- do.call(rbind, lapply(names(positions)[nearest], function(k) cache[[k]]$par))
    }
    if (nearby && !verify && !is.null(previous)) {
      fit <- fit_at(z, previous[1L, , drop = FALSE])
      if (!is.null(fit) && fit$value < cutoff) {
        cache[[key]] <- c(fit, list(verified = FALSE))
        positions[key] <<- z
        return(fit$value)
      }
    }

    fit <- fit_at(z, rbind(starts, cached$par, previous))
    # A warm fit below the cutoff still certifies this point when the
    # independent starts fail.
    if (is.null(fit) && !is.null(cached) && is.finite(cached$value) && cached$value < cutoff)
      fit <- cached[c("value", "par")]
    if (is.null(fit)) {
      cache[[key]] <- list(value = NA_real_, verified = TRUE)
      positions <<- positions[names(positions) != key]
    } else {
      # A successful earlier fit at exactly this point is also eligible.
      if (!is.null(cached) && is.finite(cached$value) && cached$value < fit$value)
        fit <- cached[c("value", "par")]
      cache[[key]] <- c(fit, list(verified = TRUE))
      if (nearby) positions[key] <<- z
    }
    cache[[key]]$value
  }
}

# Follow the component at the fitted optimum. A remote search endpoint can
# itself be supported even if the path to it contains a rejected interval.
# With check_bound = TRUE, one verified fit at a finite search bound beyond
# the first crossing reports whether the likelihood is supported again there
# (`disconnected`), without changing the reported limit. With
# warm_root = TRUE, root-finding steps request unverified values: a warm fit
# below the cutoff still certifies its point, and at() verifies any value at
# or above the cutoff before it is returned.
.msr_profile_limit <- function(at, start, bound, cutoff, tol, check_bound = FALSE,
                               warm_root = FALSE) {
  unresolved <- list(endpoint = NA_real_, bound_limited = FALSE, disconnected = FALSE)
  value <- at(start)
  if (!is.finite(value)) return(unresolved)
  if (value >= cutoff) stop("Stored optimum failed the likelihood-profile check.", call. = FALSE)
  if (start == bound) return(list(endpoint = bound, bound_limited = TRUE, disconnected = FALSE))

  grid <- if (is.finite(bound)) {
    c(seq(start, bound, length.out = 17L)[2:16], bound)
  } else {
    start + sign(bound) * .5 * 2^(0:12)
  }
  inside <- start
  for (i in seq_along(grid)) {
    z <- grid[i]
    value <- at(z, verify = i == length(grid))
    if (!is.finite(value)) return(unresolved)
    if (value >= cutoff) {
      inside_value <- at(inside, verify = !warm_root)
      if (!is.finite(inside_value) || inside_value >= cutoff) return(unresolved)
      x <- c(inside, z)
      y <- c(inside_value, value) - cutoff
      index <- order(x)
      fn <- function(z) {
        y <- at(z, verify = !warm_root) - cutoff
        if (!is.finite(y))
          stop(errorCondition("A profile refit failed within the bracket.",
                              class = "msr_profile_bracket_failure"))
        y
      }
      root <- tryCatch(stats::uniroot(fn, x[index], f.lower = y[index[1L]],
                                    f.upper = y[index[2L]], tol = tol, check.conv = TRUE)$root,
                       msr_profile_bracket_failure = function(e) NA_real_)
      disconnected <- FALSE
      if (check_bound && is.finite(root) && is.finite(bound) && z != bound) {
        far <- at(bound)
        disconnected <- is.finite(far) && far < cutoff
      }
      return(list(endpoint = root, bound_limited = FALSE, disconnected = disconnected))
    }
    inside <- z
  }
  list(endpoint = grid[length(grid)], bound_limited = TRUE, disconnected = FALSE)
}
