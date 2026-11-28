scale_information_fixture <- function(kernel = "gaussian") {
  n <- 14L
  ids <- paste0("site-", seq_len(n))
  distance <- c(.03, .12, .24, .43, .72)
  count <- outer(1 + (seq_len(n) %% 4), c(1, 2, 4, 6, 9))
  count[seq(2, n, 3), 1] <- 0
  cover <- outer(seq_len(n), distance, function(i, d) plogis(sin(i) + cos(i * d) + d))
  structure(list(kernel_dat = data.frame(habitat = cover[, 2], row.names = ids),
                 binned = list(bin_rep = distance, vsum = list(habitat = cover * count),
                               csum = list(habitat = count), point_ids = ids),
                 kernel = kernel, unit_conv = 1000, min_D = 20, max_D = 1000),
            class = "multiScaleR_data")
}

test_that("native scale information equals a direct refit of the weighted projection", {
  for (kernel in c("gaussian", "exp")) {
    p <- scale_information_fixture(kernel)
    ids <- rownames(p$kernel_dat)
    n <- length(ids)
    b <- c(1.5, -2)
    s <- c(110, 450)
    x <- cbind(intercept = 1, background = cos(seq_len(n)))
    weights <- cbind(seq(.3, 1, length.out = n), seq(1, .2, length.out = n))
    rownames(x) <- rownames(weights) <- ids
    weights[10, 1] <- 0
    pick <- c(2:5, 8, 12)
    info <- scale_information(p, "habitat", s, nuisance = x, weights = weights,
                              slope = b, selected = ids[pick])
    exposure <- function(log_s) {
      d <- p$binned$bin_rep * 1000
      z <- if (kernel == "gaussian") exp(-.5 * (d / exp(log_s))^2) else exp(-d / exp(log_s))
      drop(p$binned$vsum$habitat %*% z / (p$binned$csum$habitat %*% z))
    }
    for (j in seq_along(s)) {
      a <- exposure(log(s[j]))
      da <- (exposure(log(s[j]) + 1e-5) - exposure(log(s[j]) - 1e-5)) / 2e-5
      q <- cbind(x, a)
      naive <- function(i) {
        w <- sqrt(weights[i, j])
        stats::lm.fit(q[i, , drop = FALSE] * w, b[j] * da[i] * w)$residuals^2
      }
      expect_equal(info$site_information[pick, j], naive(pick), tolerance = 1e-8)
      others <- setdiff(seq_len(n), pick)
      truth <- vapply(others, function(i) sum(naive(c(pick, i))) - sum(naive(pick)), 0.0)
      expect_equal(unname(info$candidate_gain[others, j]), truth, tolerance = 1e-8)
    }
    expect_identical(rownames(info$candidate_gain), ids)
    expect_equal(unname(colSums(info$site_information, na.rm = TRUE)), info$information$final)
    expect_equal(info$candidate_gain["site-10", "110"], 0)
    expect_true(all(is.na(info$candidate_gain[pick, ])))
  }
})

test_that("allocation honors budgets and recomputes gains after each choice", {
  p <- scale_information_fixture()
  strata <- rep(c("west", "east"), each = 7L)
  selected <- c(1:3, 8:10)
  args <- list(kernel_inputs = p, covariate = "habitat", sigma = c(100, 260), strata = strata)
  planned <- do.call(scale_information, c(args, list(selected = selected, add = c(west = 2, east = 1))))
  expect_equal(sum(planned$added$stratum == "west"), 2L)
  expect_equal(sum(planned$added$stratum == "east"), 1L)
  expect_equal(planned$selected, c(selected, planned$added$row))
  expect_equal(sum(planned$added$gain), mean(planned$information$final - planned$information$initial))
  remaining <- c(west = 2, east = 1)
  for (i in seq_len(nrow(planned$added))) {
    ranked <- do.call(scale_information, c(args, list(selected = selected)))
    gain <- rowMeans(ranked$candidate_gain)
    gain[remaining[strata] == 0L] <- NA
    expect_equal(planned$added$row[i], unname(which.max(gain)))
    selected <- c(selected, planned$added$row[i])
    g <- planned$added$stratum[i]
    remaining[g] <- remaining[g] - 1L
  }
  all_sites <- scale_information(p, "habitat", sigma = 120)
  expect_true(all(is.na(all_sites$candidate_gain)))
  expect_equal(nrow(all_sites$added), 0L)
  expect_equal(all_sites$information$initial, all_sites$information$final)
})

test_that("degenerate information and row or budget errors are explicit", {
  p <- scale_information_fixture()
  ids <- rownames(p$kernel_dat)
  expect_equal(scale_information(p, "habitat", 100, slope = 0)$information$final, 0)
  fixed <- cbind(1, 1)[rep(1L, 14L), , drop = FALSE]
  aliased <- scale_information(p, "habitat", 100, selected = 1:5, nuisance = fixed)
  expect_lt(aliased$information$initial_rank, aliased$information$n_terms)
  expect_true(all(is.na(aliased$candidate_gain)))
  expect_error(scale_information(p, "habitat", 100, selected = 1:5, nuisance = fixed, add = 1),
               "rank-deficient")
  expect_error(scale_information(p, "habitat", 19), "min_D and max_D")
  expect_error(scale_information(p, "habitat", c(50, 50)), "distinct")
  expect_error(scale_information(p, "habitat", 100, selected = c("missing", ids[3])),
               "distinct prepared sites")
  expect_error(scale_information(p, "habitat", 100, weights = setNames(rep(1, 14), rev(ids))),
               "point IDs in order")
  expect_error(scale_information(p, "habitat", 100, selected = 1:5, strata = rep(c("a", "b"), each = 7),
                                 add = c(a = 3)), "fewer available sites")
  expect_error(scale_information(p, "habitat", 100, weights = matrix(1, 14, 2)), "one column per sigma")
  p$binned$point_ids <- rev(ids)
  expect_error(scale_information(p, "habitat", 100), "out of alignment")
  p$binned$point_ids <- NULL
  expect_silent(scale_information(p, "habitat", 100))
  p$kernel <- "expow"
  expect_error(scale_information(p, "habitat", 100), "Gaussian or negative exponential")
  p$binned <- NULL
  expect_error(scale_information(p, "habitat", 100), "binned kernel mean")
})

test_that("ordinary and grouped lean preparation support native scale information", {
  r <- terra::rast(nrows = 20L, ncols = 20L, xmin = 0, xmax = 200,
                   ymin = 0, ymax = 200, crs = "EPSG:26915")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  terra::values(r) <- sin(xy[, 1] / 33) + cos(xy[, 2] / 42)
  names(r) <- "habitat"
  points <- sf::st_as_sf(expand.grid(x = c(40, 90, 140), y = c(45, 90, 135)),
                        coords = c("x", "y"), crs = 26915)
  rownames(points) <- paste0("plot-", seq_len(nrow(points)))
  pooled <- kernel_prep(points, r, max_D = 30, store_cell_data = FALSE, verbose = FALSE)
  grouped <- kernel_prep_by_group(points, list(a = r, b = r), rep(c("a", "b", "a"), 3),
                                 max_D = 30, store_cell_data = FALSE, verbose = FALSE)
  ask <- function(x) scale_information(x, "habitat", c(10, 18), selected = rownames(points)[1:4],
                                        add = 2)
  expect_null(grouped$raw_cov)
  expect_equal(ask(grouped), ask(pooled))
  expect_identical(rownames(ask(grouped)$candidate_gain), rownames(points))
})

