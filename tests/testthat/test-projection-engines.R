# Projection smoothing engines: the FFT convolution against a direct
# zero-padded convolution, and the routing of separable (Gaussian) windows to
# terra::focal().

# Direct convolution with the centering convention of fft_convolution(): the
# kernel's middle cell (floor(dim / 2) + 1) sits over the output cell, cells
# beyond the raster are missing, and the result is transposed.
direct_convolution <- function(x, k, fun, na.rm) {
  nr <- nrow(x); nc <- ncol(x)
  ro <- floor(nrow(k) / 2); co <- floor(ncol(k) / 2)
  out <- matrix(NA_real_, nr, nc)
  for (i in seq_len(nr)) for (j in seq_len(nc)) {
    num <- 0; den <- 0; complete <- TRUE
    for (a in seq_len(nrow(k))) for (b in seq_len(ncol(k))) {
      ii <- i - (a - 1 - ro); jj <- j - (b - 1 - co)
      v <- if (ii >= 1 && ii <= nr && jj >= 1 && jj <= nc) x[ii, jj] else NA_real_
      if (is.na(v)) {
        if (k[a, b] != 0) complete <- FALSE
        next
      }
      num <- num + v * k[a, b]
      den <- den + k[a, b]
    }
    out[i, j] <- if (fun == "sum") num else if (na.rm) num / den else num / sum(k)
    if (!na.rm && !complete) out[i, j] <- NA_real_
  }
  out[is.na(x)] <- NA_real_
  t(out)
}

test_that("FFT lengths are rounded up only for large prime factors", {
  lpf <- multiScaleR:::.msr_largest_prime_factor
  expect_equal(vapply(c(1, 2, 12, 1024, 1090, 2017), lpf, numeric(1)),
               c(1, 2, 3, 2, 109, 2017))
  len <- multiScaleR:::.msr_fft_length
  expect_equal(vapply(c(1100, 1040, 1090, 2017, 103), len, numeric(1)),
               c(1100, 1040, 1125, 2025, 108))
})

test_that("fft_convolution matches a direct convolution on awkward sizes", {
  set.seed(21)
  # Uneven (asymmetric) kernels, missing cells, and every fun and na.rm
  # combination. In the last case the row length (101 + 3 - 1 = 103) is
  # prime, so the transform is padded to 108 rows.
  cases <- list(c(13, 11, 5, 3), c(17, 19, 4, 6), c(7, 31, 3, 5), c(101, 9, 3, 3))
  # On CRAN: one uneven kernel and the padded prime row length.
  for (case in cran_values(cases, cases[c(1, 4)])) {
    x <- matrix(rnorm(case[1] * case[2]), case[1], case[2])
    x[sample(length(x), 7)] <- NA
    k <- matrix(runif(case[3] * case[4]), case[3], case[4])
    for (fun in c("mean", "sum")) for (na.rm in c(TRUE, FALSE)) {
      expected <- direct_convolution(x, k, fun, na.rm)
      actual <- multiScaleR:::fft_convolution(x, k, fun = fun, na.rm = na.rm)
      info <- paste(paste(case, collapse = "x"), fun, na.rm)
      expect_identical(is.na(actual), is.na(expected), info = info)
      expect_equal(actual, expected, tolerance = 1e-10, info = info)
    }
  }
})

test_that("fft_convolution keeps full precision for values with a large offset", {
  set.seed(22)
  x <- matrix(1e6 + rnorm(15 * 12), 15, 12)
  x[c(3, 40, 77)] <- NA
  k <- matrix(runif(25), 5, 5)
  expected <- direct_convolution(x, k, "mean", TRUE)
  actual <- multiScaleR:::fft_convolution(x, k, fun = "mean", na.rm = TRUE)
  # The values vary by about 3 around 1e6; the error must stay far below that.
  expect_lt(max(abs(actual - expected), na.rm = TRUE), 1e-8)
  # A constant surface stays constant, and an all-missing one stays missing.
  constant <- multiScaleR:::fft_convolution(matrix(5e5, 9, 8), k, "mean", TRUE)
  expect_equal(constant, matrix(5e5, 8, 9), tolerance = 1e-12)
  missing <- multiScaleR:::fft_convolution(matrix(NA_real_, 6, 6), k, "mean", TRUE)
  expect_true(all(is.na(missing)))
})

test_that("only Gaussian kernel-mean windows are routed to terra::focal", {
  r <- terra::rast(nrows = 30, ncols = 40, xmin = 0, xmax = 400, ymin = 0,
                   ymax = 300, crs = "EPSG:3857")
  w <- matrix(1, 11, 11)
  use <- multiScaleR:::.msr_use_separable_focal
  if (utils::packageVersion("terra") >= "1.9-50") {
    expect_true(use("gaussian", w, r))
  } else {
    expect_false(use("gaussian", w, r))
  }
  for (kernel in c("exp", "expow", "fixed")) expect_false(use(kernel, w, r))
  # terra::focal() refuses a window more than twice the raster size.
  expect_false(use("gaussian", matrix(1, 61, 11), r))
})

test_that("routed Gaussian kernel means equal the FFT, with missing cells", {
  set.seed(23)
  r <- terra::rast(nrows = 40, ncols = 45, xmin = 0, xmax = 450, ymin = 0,
                   ymax = 400, crs = "EPSG:3857")
  x <- matrix(rnorm(40 * 45, 50, 10), 40, 45)
  x[10:16, 20:27] <- NA
  x[sample(length(x), 30)] <- NA
  terra::values(r) <- as.vector(t(x))
  names(r) <- "hab"
  for (na.rm in c(TRUE, FALSE)) {
    projected <- kernel_scale.raster(r, sigma = 25, kernel = "gaussian",
                                     na.rm = na.rm, verbose = FALSE)
    w <- multiScaleR:::.surface_kernel_weight_matrix(r, 25, NULL, "gaussian", 0.975)
    expected <- as.vector(multiScaleR:::fft_convolution(x, w, "mean", na.rm))
    actual <- terra::values(projected)[, 1]
    expect_identical(is.na(actual), is.na(expected), info = paste("na.rm", na.rm))
    expect_equal(actual, expected, tolerance = 1e-10, info = paste("na.rm", na.rm))
  }
})

test_that("matched-buffer kernel means agree between the FFT and focal engines", {
  set.seed(24)
  r <- terra::rast(nrows = 30, ncols = 32, xmin = 0, xmax = 320, ymin = 0,
                   ymax = 300, crs = "EPSG:3857")
  values <- rnorm(terra::ncell(r))
  values[c(5, 200, 431)] <- NA
  terra::values(r) <- values
  for (kernel in c("gaussian", "exp")) {
    a <- multiScaleR:::.msr_kernel_raster_one(r, 20, NULL, kernel, 0.975,
      fft = TRUE, na.rm = TRUE, buffer_radius = 60)
    b <- multiScaleR:::.msr_kernel_raster_one(r, 20, NULL, kernel, 0.975,
      fft = FALSE, na.rm = TRUE, buffer_radius = 60)
    expect_identical(is.na(terra::values(a)), is.na(terra::values(b)), info = kernel)
    expect_equal(terra::values(a), terra::values(b), tolerance = 1e-10, info = kernel)
  }
})
